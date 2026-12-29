#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "ad_gpt.h"
#include "ad_runtime.h"
#include "ad_physics.h"
#include "ad_spacecharge.h"

#ifndef AD_MAX_SPACECHARGE_PARTICLES
#define AD_MAX_SPACECHARGE_PARTICLES 64
#endif

#ifndef AD_RAW_TANGENT
#define AD_RAW_TANGENT 0
#endif

namespace {

const char AD_MAGIC_TRAJ[8] = {'G','P','T','A','D','T','0','1'};
const char AD_MAGIC_SEED[8] = {'G','P','T','A','D','S','0','1'};
const char AD_MAGIC_JAC[8]  = {'G','P','T','A','D','J','0','1'};

inline bool ad_write(FILE *f, const void *p, size_t n)
{
  return f && std::fwrite(p, 1, n, f) == n;
}

inline bool ad_read(FILE *f, void *p, size_t n)
{
  return f && std::fread(p, 1, n, f) == n;
}

inline bool ad_write_str(FILE *f, const std::string &s)
{
  const int n = (int)s.size();
  if (!ad_write(f, &n, sizeof(int))) return false;
  return n == 0 || ad_write(f, s.data(), (size_t)n);
}

inline bool ad_read_str(FILE *f, std::string &s)
{
  int n = 0;
  if (!ad_read(f, &n, sizeof(int))) return false;
  if (n < 0 || n > 4096) return false;
  s.assign((size_t)n, '\0');
  return n == 0 || ad_read(f, &s[0], (size_t)n);
}

struct ADController
{
  std::string mode;
  std::string traj_path;
  std::string aux_path;   // forward: state-Jacobian path; adjoint: seed path
  std::string grad_path;  // adjoint: gradient output
  std::vector<std::string> selectors;

  std::vector<std::pair<ADProvider*, int>> param_map;
  std::vector<std::string> param_names;
  int nparams = 0;
  int npar = 0;
  bool initialized = false;
  bool coupled = false;       // N-body space-charge map / adjoint
  int ncols = 6;              // tangent columns (6 or 6*npar)
  std::vector<int> adj_par_idx; // trajectory particle -> current pars index
  std::vector<double> zbase;    // scratch for coupled adjoint interpolation
  std::vector<unsigned char> zalive;
  std::vector<int> odeoffs;

  int offset_state = -1;
  int offset_costate = -1;
  int offset_grad = -1;

  FILE *traj_fp = nullptr;
  double last_t = 0.0;

  // Loaded forward trajectory (adjoint mode).
  std::vector<double> times;
  std::vector<double> states;      // nrec * npar * 6
  std::vector<unsigned char> alive; // nrec * npar
  std::vector<double> tstart, qpar, mpar;
  std::vector<int> pids;
  double T = 0.0;
  std::vector<double> seed;
  double reverse_eps = 0.0;
  std::vector<double> last_states;  // base mode: last mechanical states (6*npar)
};

static std::string ad_trim(const std::string &s)
{
  size_t a = 0, b = s.size();
  while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r' ||
                   s[a] == '\n')) ++a;
  while (b > a && (s[b-1] == ' ' || s[b-1] == '\t' || s[b-1] == '\r' ||
                   s[b-1] == '\n')) --b;
  return s.substr(a, b - a);
}

// Resolve selectors such as "q1.G" against the already initialized providers.
static void ad_resolve_selectors(ADController *c)
{
  for (ADProvider *p : ad_provider_list())
    for (int j = 0; j < (int)p->global_dir.size(); ++j)
      p->global_dir[j] = -1;

  c->param_map.clear();
  c->param_names.clear();
  c->nparams = (int)c->selectors.size();
  for (int g = 0; g < c->nparams; ++g)
  {
    const std::string s = ad_trim(c->selectors[g]);
    const size_t dot = s.find('.');
    if (dot == std::string::npos || dot == 0 || dot + 1 >= s.size())
      gpterror("ad: selector '%s' must have the form element.parameter\n",
               s.c_str());
    const std::string label = s.substr(0, dot);
    const std::string pname = s.substr(dot + 1);
    ADProvider *p = ad_find_provider(label);
    if (!p)
      gpterror("ad: unknown AD field element label '%s'\n", label.c_str());
    int local = -1;
    for (int j = 0; j < (int)p->pnames.size(); ++j)
      if (p->pnames[j] == pname) { local = j; break; }
    if (local < 0)
      gpterror("ad: element '%s' has no differentiable parameter '%s'\n",
               label.c_str(), pname.c_str());
    if (p->global_dir[local] >= 0)
      gpterror("ad: duplicate selector '%s'\n", s.c_str());
    p->global_dir[local] = g;
    c->param_map.push_back(std::make_pair(p, local));
    c->param_names.push_back(s);
  }
}

static void ad_write_header(ADController *c, FILE *f)
{
  int version = 1;
  int reserved = 0;
  fwrite(AD_MAGIC_TRAJ, 1, sizeof(AD_MAGIC_TRAJ), f);
  fwrite(&version, sizeof(int), 1, f);
  fwrite(&c->npar, sizeof(int), 1, f);
  fwrite(&c->nparams, sizeof(int), 1, f);
  fwrite(&reserved, sizeof(int), 1, f);
  for (const std::string &s : c->param_names)
  {
    if (!ad_write_str(f, s)) gpterror("ad: cannot write trajectory header\n");
  }
  for (int i = 0; i < c->npar; ++i)
  {
    const double ts = pars[i].tstart;
    const double q = pars[i].q;
    const double m = pars[i].m;
    const int id = pars[i].ID;
    fwrite(&ts, sizeof(double), 1, f);
    fwrite(&q, sizeof(double), 1, f);
    fwrite(&m, sizeof(double), 1, f);
    fwrite(&id, sizeof(int), 1, f);
  }
}

static void ad_write_record(ADController *c, FILE *f, double t,
                            const double *x)
{
  fwrite(&t, sizeof(double), 1, f);
  for (int i = 0; i < c->npar; ++i)
  {
    const bool al = (x && pars[i].alive);
    const double aflag = al ? 1.0 : 0.0;
    fwrite(&aflag, sizeof(double), 1, f);
    double z[6] = {0,0,0,0,0,0};
    if (al)
      for (int k = 0; k < 6; ++k)
        z[k] = x[pars[i].odeoff + k];
    fwrite(z, sizeof(double), 6, f);
  }
  c->last_t = t;
}

static bool ad_load_trajectory(ADController *c)
{
  FILE *f = std::fopen(c->traj_path.c_str(), "rb");
  if (!f) return false;
  char magic[8];
  int version = 0, npar = 0, nparam = 0, reserved = 0;
  if (!ad_read(f, magic, 8) || std::memcmp(magic, AD_MAGIC_TRAJ, 8) != 0)
  { std::fclose(f); return false; }
  if (!ad_read(f, &version, sizeof(int)) || version != 1 ||
      !ad_read(f, &npar, sizeof(int)) ||
      !ad_read(f, &nparam, sizeof(int)) ||
      !ad_read(f, &reserved, sizeof(int)))
  { std::fclose(f); return false; }
  if (npar <= 0 || nparam < 0)
  { std::fclose(f); return false; }
  if (nparam != c->nparams)
  { std::fclose(f); return false; }

  c->npar = npar;
  std::vector<std::string> names(nparam);
  for (int g = 0; g < nparam; ++g)
    if (!ad_read_str(f, names[g])) { std::fclose(f); return false; }
  c->param_names = names;
  c->tstart.resize(npar);
  c->qpar.resize(npar);
  c->mpar.resize(npar);
  c->pids.resize(npar);
  for (int i = 0; i < npar; ++i)
  {
    if (!ad_read(f, &c->tstart[i], sizeof(double)) ||
        !ad_read(f, &c->qpar[i], sizeof(double)) ||
        !ad_read(f, &c->mpar[i], sizeof(double)) ||
        !ad_read(f, &c->pids[i], sizeof(int)))
    { std::fclose(f); return false; }
  }

  c->times.clear();
  c->states.clear();
  c->alive.clear();
  for (;;)
  {
    double t = 0.0;
    const size_t got = std::fread(&t, sizeof(double), 1, f);
    if (got == 0) break;
    c->times.push_back(t);
    for (int i = 0; i < npar; ++i)
    {
      double aflag = 0.0, z[6];
      if (!ad_read(f, &aflag, sizeof(double)) ||
          !ad_read(f, z, 6 * sizeof(double)))
      { std::fclose(f); return false; }
      c->alive.push_back((unsigned char)(aflag != 0.0 ? 1 : 0));
      for (int k = 0; k < 6; ++k) c->states.push_back(z[k]);
    }
  }
  std::fclose(f);
  if (c->times.empty()) return false;
  c->T = c->times.back();
  return true;
}

static bool ad_load_seed(ADController *c)
{
  FILE *f = std::fopen(c->aux_path.c_str(), "rb");
  if (!f) return false;
  char magic[8];
  int version = 0, npar = 0;
  if (!ad_read(f, magic, 8) || std::memcmp(magic, AD_MAGIC_SEED, 8) != 0 ||
      !ad_read(f, &version, sizeof(int)) || version != 1 ||
      !ad_read(f, &npar, sizeof(int)) || npar != c->npar)
  { std::fclose(f); return false; }
  c->seed.assign((size_t)npar * 6, 0.0);
  if (!ad_read(f, c->seed.data(), (size_t)npar * 6 * sizeof(double)))
  { std::fclose(f); return false; }
  std::fclose(f);
  return true;
}

// Vector potential in the Poincare gauge, A(r) = int_0^1 lambda B(lambda r) x r
// dlambda, together with dA/dr.  This is valid for any divergence-free static
// magnetic field that decays at infinity and avoids attaching an arbitrary
// analytic gauge to every element implementation.  The field is evaluated by
// the same AD providers that are used in the adjoint pass.
//
// The integrand is smooth in lambda, but it is *not* uniformly resolved by a
// single fixed rule: a field localized on a scale sigma (a Gaussian lens, a
// short solenoid) is seen from a point a distance |d| away as a bump of width
// sigma/|d| in lambda.  A fixed uniform rule therefore under-resolves the
// fringe region of a long lattice, which shows up as a spurious canonical
// residual in the symplectic gate and as a biased K matrix in the reverse
// perturbation pass.  Two rules are provided:
//   * adaptive mode (gauge_panels == 0): Gauss-Kronrod 7/15 with a local
//     error estimate, bisecting the worst interval until the summed estimate
//     is below gauge_tol or the panel cap is reached;
//   * fixed mode (gauge_panels > 0): composite 8-point Gauss-Legendre on a
//     fixed number of panels, kept for diagnostics and A/B comparisons.
namespace {

// 8-point Gauss-Legendre rule on [-1,1]; exact through degree 15, so a single
// panel already integrates any polynomial transverse field exactly.
const double AD_GL8_X[8] = {
  -0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
  -0.1834346424956498,  0.1834346424956498,  0.5255324099163290,
   0.7966664774136267,  0.9602898564975363
};
const double AD_GL8_W[8] = {
  0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
  0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
  0.2223810344533745, 0.1012285362903763
};

struct AdGaugeSettings
{
  // panels > 0 forces that exact panel count and disables refinement.
  int panels;
  int min_panels;
  int max_panels;
  double tol;
  double abs_floor_B;   // T, floor for the dA/dr convergence test
  double abs_floor_A;   // T m, floor for the A convergence test
};

int ad_gauge_env_int(const char *name, int fallback)
{
  const char *s = std::getenv(name);
  if (!s || !*s) return fallback;
  char *end = nullptr;
  const long v = std::strtol(s, &end, 10);
  if (end == s || v < 0 || v > 100000) return fallback;
  return (int)v;
}

double ad_gauge_env_double(const char *name, double fallback)
{
  const char *s = std::getenv(name);
  if (!s || !*s) return fallback;
  char *end = nullptr;
  const double v = std::strtod(s, &end);
  if (end == s || !(v > 0.0) || !std::isfinite(v)) return fallback;
  return v;
}

const AdGaugeSettings &ad_gauge_settings()
{
  static const AdGaugeSettings s = [] {
    AdGaugeSettings v;
    v.panels = ad_gauge_env_int("GPT_AD_GAUGE_PANELS", 0);
    v.min_panels = ad_gauge_env_int("GPT_AD_GAUGE_MIN_PANELS", 1);
    v.max_panels = ad_gauge_env_int("GPT_AD_GAUGE_MAX_PANELS", 256);
    v.tol = ad_gauge_env_double("GPT_AD_GAUGE_TOL", 1e-11);
    v.abs_floor_B = 1e-15;
    v.abs_floor_A = 1e-18;
    if (v.min_panels < 1) v.min_panels = 1;
    if (v.max_panels < v.min_panels) v.max_panels = v.min_panels;
    return v;
  }();
  return s;
}

void ad_A_grad_rule(const double r[3], double t, int panels,
                    double A[3], double dAdr[3][3])
{
  for (int i = 0; i < 3; ++i)
  {
    A[i] = 0.0;
    for (int j = 0; j < 3; ++j) dAdr[i][j] = 0.0;
  }
  const double inv_panels = 1.0 / (double)panels;
  for (ADProvider *pr : ad_provider_list())
  {
    if (!pr->has_magnetic) continue;
    // Element-specific analytic vector potential (point dipole, hard-edge
    // multipoles, ...).
    double Ap[3], dAp[3][3];
    for (int i = 0; i < 3; ++i)
    {
      Ap[i] = 0.0;
      for (int j = 0; j < 3; ++j) dAp[i][j] = 0.0;
    }
    if (pr->eval_A_grad_analytic(r, t, Ap, dAp))
    {
      for (int i = 0; i < 3; ++i)
      {
        A[i] += Ap[i];
        for (int j = 0; j < 3; ++j) dAdr[i][j] += dAp[i][j];
      }
      continue;
    }
    // Generic Poincare gauge centred on this element's own origin.  Using a
    // per-element origin keeps the integration segment near the element and
    // away from unrelated singularities.
    const double O[3] = {pr->A_origin[0], pr->A_origin[1], pr->A_origin[2]};
    const double dvec[3] = {r[0] - O[0], r[1] - O[1], r[2] - O[2]};
    for (int panel = 0; panel < panels; ++panel)
    {
      for (int q = 0; q < 8; ++q)
      {
        const double lam = (panel + 0.5 * (AD_GL8_X[q] + 1.0)) * inv_panels;
        const double w = AD_GL8_W[q] * 0.5 * inv_panels;
        const double pt[3] = {
          O[0] + lam * dvec[0],
          O[1] + lam * dvec[1],
          O[2] + lam * dvec[2]
        };
        double E[3], B[3];
        double dEdr[3][3], dBdr[3][3];
        double dEdp[AD_MAX_LOCAL_PARAMS][3], dBdp[AD_MAX_LOCAL_PARAMS][3];
        ad_eval_wcs_full(pr, pt, t, E, B, dEdr, dBdr, dEdp, dBdp);
        double Bxd[3];
        ad_cross(B, dvec, Bxd);
        for (int i = 0; i < 3; ++i) A[i] += w * lam * Bxd[i];
        for (int j = 0; j < 3; ++j)
        {
          double dbcol[3] = {dBdr[0][j], dBdr[1][j], dBdr[2][j]};
          double dbxd[3];
          ad_cross(dbcol, dvec, dbxd);
          double ej[3] = {0, 0, 0};
          ej[j] = 1.0;
          double Bxj[3];
          ad_cross(B, ej, Bxj);
          for (int i = 0; i < 3; ++i)
            dAdr[i][j] += w * lam * (lam * dbxd[i] + Bxj[i]);
        }
      }
    }
  }
}

}  // namespace

// Refinement stopped at the panel cap while the error estimate was still
// above gauge_tol: the canonical residual is then limited by this quadrature
// rather than by the transport.  A single run evaluates A at many points
// (gate, tangent path, adjoint path); the call that matters is the one with
// the largest field gradient, so keep the worst candidate and report it once
// at exit.
struct AdGaugeWarn
{
  bool pending = false;
  int panels = 0;
  double rel_change = 0.0;
  double t = 0.0;
  double na = 0.0;
  double nk = 0.0;
};

static AdGaugeWarn g_gauge_warn;

static void ad_gauge_flush_warning()
{
  if (!g_gauge_warn.pending) return;
  std::fprintf(stderr,
               "AD warning: Poincare-gauge quadrature did not converge "
               "within gauge_max_panels=%d intervals (estimated relative "
               "error %.1e at t=%.6e, |A|=%.2e, |dA/dr|=%.2e); the canonical "
               "residual may be quadrature-limited.  Raise "
               "GPT_AD_GAUGE_MAX_PANELS or [numerics] gauge_max_panels and "
               "re-check.\n",
               g_gauge_warn.panels, g_gauge_warn.rel_change, g_gauge_warn.t,
               g_gauge_warn.na, g_gauge_warn.nk);
  std::fflush(stderr);
}

static void ad_gauge_note_unconverged(int panels, double rel_change,
                                      const double A[3],
                                      const double dAdr[3][3], double t)
{
  // The error estimate has its own round-off floor (50 eps * |f|), so a
  // field-free point either converges immediately or reports a relative
  // error at the eps level.  Do not mask a missed layer by absolute size:
  // the integral can be tiny while the rule has failed to see its peak.
  if (!(rel_change > 1e-9)) return;
  double na = 0.0, nk = 0.0;
  for (int i = 0; i < 3; ++i)
  {
    na = std::max(na, std::fabs(A[i]));
    for (int j = 0; j < 3; ++j) nk = std::max(nk, std::fabs(dAdr[i][j]));
  }
  if (!g_gauge_warn.pending)
  {
    static bool registered = false;
    if (!registered)
    {
      registered = true;
      std::atexit(ad_gauge_flush_warning);
    }
  }
  else if (nk < g_gauge_warn.nk)
  {
    return;  // a point deeper in a field is the meaningful one
  }
  g_gauge_warn.pending = true;
  g_gauge_warn.panels = panels;
  g_gauge_warn.rel_change = rel_change;
  g_gauge_warn.t = t;
  g_gauge_warn.na = na;
  g_gauge_warn.nk = nk;
}

// ---------------------------------------------------------------------------
// Adaptive Gauss-Kronrod 7/15 quadrature for the Poincare gauge.
//
// The 15-point Kronrod rule and the embedded 7-point Gauss rule give a local
// error estimate for every component of (A, dA/dr) on each interval.  The
// interval with the largest normalized error is bisected until the summed
// estimate satisfies the tolerance or the panel cap is reached.  Unlike
// uniform panel doubling, the work follows the structure of the integrand:
// a short field seen from far away needs O(log(|r|/width)) intervals rather
// than O(|r|/width) uniform panels.
// ---------------------------------------------------------------------------
namespace {

// 15-point Kronrod nodes (positive half, index 7 is zero) and weights on
// [-1,1].  The embedded 7-point Gauss rule uses nodes 1, 3, 5, 7.
const double AD_GK15_X[8] = {
  0.991455371120812639206854697526329,
  0.949107912342758524526189684047851,
  0.864864423359769072789712788640926,
  0.741531185599394439863864773280788,
  0.586087235467691130294144838258730,
  0.405845151377397166906606412076961,
  0.207784955007898467600689403773245,
  0.000000000000000000000000000000000
};
const double AD_GK15_WK[8] = {
  0.022935322010529224963732008058970,
  0.063092092629978553290700663189204,
  0.104790010322250183839876322541518,
  0.140653259715525918745189590510238,
  0.169004726639267902826583426598550,
  0.190350578064785409913256402421014,
  0.204432940075298892414161999234649,
  0.209482141084727828012999174891714
};
const double AD_GK15_WG[4] = {
  0.129484966168869693270611432679082,
  0.279705391489276667901467771423780,
  0.381830050505118944950369775488975,
  0.417959183673469387755102040816327
};

// Integrated components: A[0..2], then dA/dr[i][j] at 3 + 3*i + j.
enum { AD_GQ_DIM = 12 };

struct AdGaugeIntegrand
{
  const ADProvider *provider;
  double dvec[3];    // particle position minus this element's gauge origin
  double origin[3];  // the element's gauge origin
};

struct AdGaugePanel
{
  int g;                    // index into the integrand list
  double a, b;              // interval in lambda
  double v[AD_GQ_DIM];      // Kronrod estimate over [a,b]
  double err[AD_GQ_DIM];    // estimated error over [a,b]
  double gmin;              // |lambda (B x dvec)| at the smallest node
};

static void ad_gauge_pt(const AdGaugeIntegrand &g, double lam, double pt[3])
{
  for (int i = 0; i < 3; ++i) pt[i] = g.origin[i] + lam * g.dvec[i];
}

static void ad_gauge_bxd(const AdGaugeIntegrand &g, double t, double lam,
                         double out[3])
{
  double pt[3];
  ad_gauge_pt(g, lam, pt);
  double E[3], B[3], dEdr[3][3], dBdr[3][3];
  double dEdp[AD_MAX_LOCAL_PARAMS][3], dBdp[AD_MAX_LOCAL_PARAMS][3];
  ad_eval_wcs_full(g.provider, pt, t, E, B, dEdr, dBdr, dEdp, dBdp);
  ad_cross(B, g.dvec, out);
}

static void ad_gauge_eval(const AdGaugeIntegrand &g, double t, double lam,
                          double out[AD_GQ_DIM])
{
  double pt[3];
  ad_gauge_pt(g, lam, pt);
  double E[3], B[3], dEdr[3][3], dBdr[3][3];
  double dEdp[AD_MAX_LOCAL_PARAMS][3], dBdp[AD_MAX_LOCAL_PARAMS][3];
  ad_eval_wcs_full(g.provider, pt, t, E, B, dEdr, dBdr, dEdp, dBdp);
  double Bxd[3];
  ad_cross(B, g.dvec, Bxd);
  for (int i = 0; i < 3; ++i) out[i] = lam * Bxd[i];
  for (int j = 0; j < 3; ++j)
  {
    const double dbcol[3] = {dBdr[0][j], dBdr[1][j], dBdr[2][j]};
    double dbxd[3];
    ad_cross(dbcol, g.dvec, dbxd);
    double ej[3] = {0.0, 0.0, 0.0};
    ej[j] = 1.0;
    double Bxj[3];
    ad_cross(B, ej, Bxj);
    for (int i = 0; i < 3; ++i)
      out[3 + 3 * i + j] = lam * (lam * dbxd[i] + Bxj[i]);
  }
}

// Evaluate the Gauss-Kronrod pair on [a,b].  The error estimate follows the
// QUADPACK qk15 scaling (resasc), with a round-off floor.
static void ad_gauge_gk15(const AdGaugeIntegrand &g, double t,
                          double a, double b, int gidx, AdGaugePanel *p)
{
  const double c = 0.5 * (a + b);
  const double h = 0.5 * (b - a);
  double fc[AD_GQ_DIM];
  ad_gauge_eval(g, t, c, fc);
  double f1[7][AD_GQ_DIM], f2[7][AD_GQ_DIM];
  double resk[AD_GQ_DIM], resg[AD_GQ_DIM], resabs[AD_GQ_DIM];
  for (int m = 0; m < AD_GQ_DIM; ++m)
  {
    resk[m] = AD_GK15_WK[7] * fc[m];
    resg[m] = AD_GK15_WG[3] * fc[m];
    resabs[m] = AD_GK15_WK[7] * std::fabs(fc[m]);
  }
  for (int k = 0; k < 7; ++k)
  {
    const double x = AD_GK15_X[k];
    ad_gauge_eval(g, t, c - h * x, f1[k]);
    ad_gauge_eval(g, t, c + h * x, f2[k]);
    for (int m = 0; m < AD_GQ_DIM; ++m)
    {
      resk[m] += AD_GK15_WK[k] * (f1[k][m] + f2[k][m]);
      resabs[m] += AD_GK15_WK[k] *
          (std::fabs(f1[k][m]) + std::fabs(f2[k][m]));
    }
    if (k == 1)
      for (int m = 0; m < AD_GQ_DIM; ++m)
        resg[m] += AD_GK15_WG[0] * (f1[k][m] + f2[k][m]);
    else if (k == 3)
      for (int m = 0; m < AD_GQ_DIM; ++m)
        resg[m] += AD_GK15_WG[1] * (f1[k][m] + f2[k][m]);
    else if (k == 5)
      for (int m = 0; m < AD_GQ_DIM; ++m)
        resg[m] += AD_GK15_WG[2] * (f1[k][m] + f2[k][m]);
  }
  double resasc[AD_GQ_DIM];
  for (int m = 0; m < AD_GQ_DIM; ++m)
  {
    const double mean = 0.5 * resk[m];
    resasc[m] = AD_GK15_WK[7] * std::fabs(fc[m] - mean);
    for (int k = 0; k < 7; ++k)
      resasc[m] += AD_GK15_WK[k] *
          (std::fabs(f1[k][m] - mean) + std::fabs(f2[k][m] - mean));
  }
  const double eps = std::numeric_limits<double>::epsilon();
  for (int m = 0; m < AD_GQ_DIM; ++m)
  {
    double e = std::fabs(resk[m] - resg[m]);
    if (resasc[m] != 0.0 && e != 0.0)
      e = resasc[m] * std::min(1.0,
                               std::pow(200.0 * e / resasc[m], 1.5));
    e = std::max(e, 50.0 * eps * resabs[m]);
    p->v[m] = resk[m] * h;
    p->err[m] = e * h;
  }
  p->g = gidx;
  p->a = a;
  p->b = b;
  p->gmin = std::max(std::fabs(f1[0][0]),
                     std::max(std::fabs(f1[0][1]), std::fabs(f1[0][2])));
}

// Adaptive driver.  Returns true when the summed error estimate satisfies
// gauge_tol.  On a false return the current best values are still stored in
// A/dAdr and rel_err describes the state for the stderr warning.
static bool ad_A_grad_adaptive(const double r[3], double t,
                               double A[3], double dAdr[3][3],
                               double *rel_err)
{
  const AdGaugeSettings &s = ad_gauge_settings();
  double base[AD_GQ_DIM];
  for (int m = 0; m < AD_GQ_DIM; ++m) base[m] = 0.0;
  std::vector<AdGaugeIntegrand> integ;
  for (ADProvider *pr : ad_provider_list())
  {
    if (!pr || !pr->has_magnetic) continue;
    double Ap[3], dAp[3][3];
    for (int i = 0; i < 3; ++i)
    {
      Ap[i] = 0.0;
      for (int j = 0; j < 3; ++j) dAp[i][j] = 0.0;
    }
    if (pr->eval_A_grad_analytic(r, t, Ap, dAp))
    {
      for (int i = 0; i < 3; ++i)
      {
        base[i] += Ap[i];
        for (int j = 0; j < 3; ++j)
          base[3 + 3 * i + j] += dAp[i][j];
      }
      continue;
    }
    AdGaugeIntegrand g;
    g.provider = pr;
    for (int i = 0; i < 3; ++i)
    {
      g.origin[i] = pr->A_origin[i];
      g.dvec[i] = r[i] - pr->A_origin[i];
    }
    if (g.dvec[0] * g.dvec[0] + g.dvec[1] * g.dvec[1] +
        g.dvec[2] * g.dvec[2] <= 0.0)
      continue;  // zero-length segment: this element contributes nothing
    integ.push_back(g);
  }
  if (integ.empty())
  {
    for (int i = 0; i < 3; ++i)
    {
      A[i] = base[i];
      for (int j = 0; j < 3; ++j) dAdr[i][j] = base[3 + 3 * i + j];
    }
    *rel_err = 0.0;
    return true;
  }

  const int min_panels = std::max(1, s.min_panels);
  const int max_panels = std::max(min_panels, s.max_panels);
  std::vector<AdGaugePanel> panels;
  panels.reserve((size_t)min_panels * integ.size() * 2 + 8);
  for (int gi = 0; gi < (int)integ.size(); ++gi)
  {
    for (int k = 0; k < min_panels; ++k)
    {
      AdGaugePanel p;
      ad_gauge_gk15(integ[gi], t, (double)k / min_panels,
                    (double)(k + 1) / min_panels, gi, &p);
      panels.push_back(p);
    }
  }

  // Boundary-layer guard at lambda=0.  A localized element whose gauge
  // origin is its field centre has its field peak at lambda=0; when the
  // particle is far away the layer is only width/|dvec| wide.  A rule whose
  // smallest node lies outside the layer sees an apparently smooth zero and
  // returns a small error estimate, even though the integral is O(width^2)
  // and can dominate the canonical momentum.  Bisect the leftmost interval
  // until a node of the rule lies inside the layer (or the interval becomes
  // negligible).  The check uses the field at the origin, which is one extra
  // field evaluation per integrand.
  bool layer_unresolved = false;
  for (int gi = 0; gi < (int)integ.size(); ++gi)
  {
    double b0[3];
    ad_gauge_bxd(integ[gi], t, 0.0, b0);
    const double s0 = std::max(std::fabs(b0[0]),
                               std::max(std::fabs(b0[1]),
                                        std::fabs(b0[2])));
    if (!(s0 > 0.0)) continue;
    for (int iter = 0; iter < 64; ++iter)
    {
      int left = -1, count = 0;
      for (int k = 0; k < (int)panels.size(); ++k)
      {
        if (panels[k].g != gi) continue;
        ++count;
        if (panels[k].a == 0.0) left = k;
      }
      if (left < 0) break;  // no interval starts at zero (should not happen)
      const double b = panels[left].b;
      const double lam_min = 0.5 * b * (1.0 - AD_GK15_X[0]);
      if (panels[left].gmin >= 0.1 * lam_min * s0)
        break;  // a node of the rule lies inside the layer
      // The layer is still unresolved.  If there is no budget left (or the
      // interval is at the double-precision floor) remember that the error
      // estimate below is blind to the missing peak.
      if (count >= max_panels || b <= 1e-13 || iter == 63)
      {
        layer_unresolved = true;
        break;
      }
      AdGaugePanel p1, p2;
      ad_gauge_gk15(integ[gi], t, 0.0, 0.5 * b, gi, &p1);
      ad_gauge_gk15(integ[gi], t, 0.5 * b, b, gi, &p2);
      panels[left] = p1;
      panels.push_back(p2);
    }
  }

  double v[AD_GQ_DIM];
  double rel = 0.0;
  bool converged = false;
  for (;;)
  {
    double e[AD_GQ_DIM];
    for (int m = 0; m < AD_GQ_DIM; ++m)
    {
      v[m] = base[m];
      e[m] = 0.0;
    }
    for (size_t k = 0; k < panels.size(); ++k)
    {
      for (int m = 0; m < AD_GQ_DIM; ++m)
      {
        v[m] += panels[k].v[m];
        e[m] += panels[k].err[m];
      }
    }
    double scaleA = 0.0, scaleK = 0.0, errA = 0.0, errK = 0.0;
    for (int i = 0; i < 3; ++i)
    {
      scaleA = std::max(scaleA, std::fabs(v[i]));
      errA = std::max(errA, e[i]);
      for (int j = 0; j < 3; ++j)
      {
        scaleK = std::max(scaleK, std::fabs(v[3 + 3 * i + j]));
        errK = std::max(errK, e[3 + 3 * i + j]);
      }
    }
    const double denA = s.tol * scaleA + s.abs_floor_A;
    const double denK = s.tol * scaleK + s.abs_floor_B;
    converged = errA <= denA && errK <= denK;
    rel = 0.0;
    if (scaleA > 0.0) rel = std::max(rel, errA / scaleA);
    if (scaleK > 0.0) rel = std::max(rel, errK / scaleK);
    if (converged) break;

    int best = -1;
    double best_score = 0.0;
    for (size_t k = 0; k < panels.size(); ++k)
    {
      const int gi = panels[k].g;
      int count = 0;
      for (size_t q = 0; q < panels.size(); ++q)
        if (panels[q].g == gi) ++count;
      if (count >= max_panels) continue;
      double score = 0.0;
      for (int m = 0; m < AD_GQ_DIM; ++m)
      {
        const double den = (m < 3) ? denA : denK;
        score = std::max(score, panels[k].err[m] / den);
      }
      if (score > best_score)
      {
        best_score = score;
        best = (int)k;
      }
    }
    if (best < 0) break;  // every integrand is at the panel cap
    const AdGaugePanel p = panels[best];
    AdGaugePanel p1, p2;
    const double mid = 0.5 * (p.a + p.b);
    ad_gauge_gk15(integ[p.g], t, p.a, mid, p.g, &p1);
    ad_gauge_gk15(integ[p.g], t, mid, p.b, p.g, &p2);
    panels[best] = p1;
    panels.push_back(p2);
  }
  for (int i = 0; i < 3; ++i)
  {
    A[i] = v[i];
    for (int j = 0; j < 3; ++j) dAdr[i][j] = v[3 + 3 * i + j];
  }
  if (layer_unresolved)
  {
    // The error estimate cannot see a peak that no node of the rule reached.
    // Report a large relative error so the caller emits the warning even if
    // the sampled values happen to be tiny.
    rel = std::max(rel, 1.0);
    converged = false;
  }
  *rel_err = rel;
  return converged;
}

}  // namespace

static void ad_A_grad(const double r[3], double t,
                      double A[3], double dAdr[3][3])
{
  const AdGaugeSettings &s = ad_gauge_settings();
  if (s.panels > 0)
  {
    ad_A_grad_rule(r, t, s.panels, A, dAdr);
    return;
  }
  double rel = 0.0;
  if (!ad_A_grad_adaptive(r, t, A, dAdr, &rel))
    ad_gauge_note_unconverged(s.max_panels, rel, A, dAdr, t);
}

static void ad_write_jacobian(ADController *c)
{
  if (c->aux_path.empty()) return;
  FILE *f = std::fopen(c->aux_path.c_str(), "wb");
  if (!f) { gptwarning("ad: cannot write state Jacobian file '%s'\n",
                        c->aux_path.c_str()); return; }
  if (c->coupled)
  {
    const int ncols = 6 * c->npar;
    int version = 2;
    int ncols_hdr = ncols;
    fwrite(AD_MAGIC_JAC, 1, sizeof(AD_MAGIC_JAC), f);
    fwrite(&version, sizeof(int), 1, f);
    fwrite(&c->npar, sizeof(int), 1, f);
    fwrite(&ncols_hdr, sizeof(int), 1, f);
    fwrite(&c->last_t, sizeof(double), 1, f);
    // Row-major (6N)x(6N) mechanical->canonical transport map.  Each target
    // particle's final momentum is P_i = p_i + k_i A(r_i); the top rows are
    // unchanged.  The columns were initialized in canonical variables.
    for (int i = 0; i < c->npar; ++i)
    {
      double rfinal[3] = {0,0,0};
      if (i < (int)c->odeoffs.size())
        for (int k = 0; k < 3; ++k)
          rfinal[k] = odeinfo.x[c->odeoffs[i] + k];
      double Af[3], dAf[3][3];
      ad_A_grad(rfinal, c->last_t, Af, dAf);
      const double kfac = c->qpar[i] / (c->mpar[i] * gpt_c);
      for (int cidx = 0; cidx < 6; ++cidx)
      {
        for (int col = 0; col < ncols; ++col)
        {
          const int base = c->offset_state + (i * ncols + col) * 6;
          double out = 0.0;
          if (base >= 0 && base + 6 <= (int)odeinfo.x.size())
          {
            out = odeinfo.x[base + cidx];
            if (cidx >= 3)
            {
              double add = 0.0;
              for (int j = 0; j < 3; ++j)
                add += dAf[cidx - 3][j] * odeinfo.x[base + j];
              out += kfac * add;
            }
          }
          fwrite(&out, sizeof(double), 1, f);
        }
      }
    }
    std::fclose(f);
    return;
  }

  int version = 1;
  fwrite(AD_MAGIC_JAC, 1, sizeof(AD_MAGIC_JAC), f);
  fwrite(&version, sizeof(int), 1, f);
  fwrite(&c->npar, sizeof(int), 1, f);
  fwrite(&c->last_t, sizeof(double), 1, f);
  for (int i = 0; i < c->npar; ++i)
  {
    double rfinal[3] = {0,0,0};
    if (i < (int)c->odeoffs.size())
      for (int k = 0; k < 3; ++k)
        rfinal[k] = odeinfo.x[c->odeoffs[i] + k];
    double Af[3], dAf[3][3];
    ad_A_grad(rfinal, c->last_t, Af, dAf);
    const double kfac = c->qpar[i] / (c->mpar[i] * gpt_c);
    // Stored as M[c][a] = d z_c(final) / d z_a(initial), row-major.
    for (int cidx = 0; cidx < 6; ++cidx)
      for (int a = 0; a < 6; ++a)
      {
        double v[6];
        for (int comp = 0; comp < 6; ++comp)
        {
          const int idx = c->offset_state + i * 36 + a * 6 + comp;
          v[comp] = (idx >= 0 && idx < (int)odeinfo.x.size())
                    ? odeinfo.x[idx] : 0.0;
        }
        double vc[6] = {v[0], v[1], v[2], v[3], v[4], v[5]};
#if AD_RAW_TANGENT
        const double out = v[cidx];
#else
        if (cidx < 3)
          vc[cidx] = v[cidx];
        else
        {
          // P = p + (q/(m c)) A.  The rows of the canonical transform are
          // [I,0; k A_r,I]; the top rows are unchanged.
          double add = 0.0;
          for (int j = 0; j < 3; ++j)
            add += dAf[cidx - 3][j] * v[j];
          vc[cidx] = v[cidx] + kfac * add;
        }
        const double out = vc[cidx];
#endif
        fwrite(&out, sizeof(double), 1, f);
      }
  }
  std::fclose(f);
}

static void ad_write_gradient(ADController *c)
{
  if (c->grad_path.empty()) return;
  FILE *f = std::fopen(c->grad_path.c_str(), "w");
  if (!f) { gptwarning("ad: cannot write gradient file '%s'\n",
                        c->grad_path.c_str()); return; }
  std::fprintf(f, "%s\n",
               c->mode == "reverse"
                   ? "# GPT nonlinear reverse-perturbation gradient"
                   : "# GPT continuous-adjoint gradient");
  std::fprintf(f, "nparam %d\n", c->nparams);
  std::fprintf(f, "npar %d\n", c->npar);
  std::fprintf(f, "T %.17g\n", c->T);
  for (int g = 0; g < c->nparams; ++g)
  {
    const int idx = c->offset_grad + g;
    const double v = (c->offset_grad >= 0 && idx < (int)odeinfo.x.size())
                     ? odeinfo.x[idx] : 0.0;
    std::fprintf(f, "%s %.17g\n", c->param_names[g].c_str(), v);
  }
  std::fclose(f);
}

// Find the two bracketing records for time t.  Returns false if t is outside
// the stored range.  Duplicate times are tolerated by taking the nearest one.
static bool ad_bracket(const ADController *c, double t, int &j)
{
  if (c->times.empty()) return false;
  if (t <= c->times.front()) { j = 0; return true; }
  if (t >= c->times.back()) { j = (int)c->times.size() - 1; return true; }
  std::vector<double>::const_iterator it =
      std::upper_bound(c->times.begin(), c->times.end(), t);
  j = (int)(it - c->times.begin()) - 1;
  if (j < 0) j = 0;
  return true;
}

// Interpolate base state z_i(t).  Four-point Lagrange interpolation is used
// when four consecutive alive samples are available; otherwise linear.
static bool ad_state_at(const ADController *c, int i, double t, double z[6])
{
  int j = 0;
  if (!ad_bracket(c, t, j)) return false;
  const int nr = (int)c->times.size();
  if (nr == 1)
  {
    if (!c->alive[(size_t)i]) return false;
    for (int k = 0; k < 6; ++k)
      z[k] = c->states[((size_t)j * c->npar + i) * 6 + k];
    return true;
  }
  if (t <= c->times.front())
  {
    if (!c->alive[(size_t)i]) return false;
    for (int k = 0; k < 6; ++k)
      z[k] = c->states[((size_t)j * c->npar + i) * 6 + k];
    return true;
  }
  if (t >= c->times.back())
  {
    if (!c->alive[(size_t)j * c->npar + i]) return false;
    for (int k = 0; k < 6; ++k)
      z[k] = c->states[((size_t)j * c->npar + i) * 6 + k];
    return true;
  }

  int j1 = j + 1;
  if (j1 >= nr) j1 = nr - 1;
  const bool a0 = c->alive[(size_t)j * c->npar + i] != 0;
  const bool a1 = c->alive[(size_t)j1 * c->npar + i] != 0;
  if (!a0 || !a1) return false;

  // Try cubic interpolation on j-1,j,j+1,j+2.
  const int idx[4] = {j - 1, j, j1, j + 2};
  bool allAlive = (j - 1 >= 0 && j + 2 < nr);
  for (int q = 0; q < 4 && allAlive; ++q)
    if (!c->alive[(size_t)idx[q] * c->npar + i]) allAlive = false;
  for (int q = 0; q < 4 && allAlive; ++q)
    for (int r = q + 1; r < 4; ++r)
      if (c->times[idx[q]] == c->times[idx[r]]) allAlive = false;
  const double t0 = c->times[j], t1 = c->times[j1];
  const double den = t1 - t0;
  if (!allAlive || std::fabs(den) < 1e-300)
  {
    const double w = (std::fabs(den) > 1e-300) ? (t - t0) / den : 0.0;
    for (int k = 0; k < 6; ++k)
    {
      const double v0 = c->states[((size_t)j * c->npar + i) * 6 + k];
      const double v1 = c->states[((size_t)j1 * c->npar + i) * 6 + k];
      z[k] = v0 + w * (v1 - v0);
    }
    return true;
  }
  for (int k = 0; k < 6; ++k)
  {
    double val = 0.0;
    for (int a = 0; a < 4; ++a)
    {
      double w = 1.0;
      for (int b = 0; b < 4; ++b)
        if (a != b) w *= (t - c->times[idx[b]]) /
                         (c->times[idx[a]] - c->times[idx[b]]);
      val += w * c->states[((size_t)idx[a] * c->npar + i) * 6 + k];
    }
    z[k] = val;
  }
  return true;
}

// Interpolation data shared by all particles at one fpr call.  The bracket and
// the four-point Lagrange weights depend only on the global time, not on the
// particle; computing them once per RHS is a large saving for N-body beams.
struct ADInterp
{
  int j = 0;
  int j1 = 0;
  int idx[4] = {0, 0, 0, 0};
  double wc[4] = {0.0, 0.0, 0.0, 0.0};
  double wl = 0.0;
  bool at_start = false;
  bool at_end = false;
  bool cubic_ok = false;
};

static bool ad_interp_prepare(const ADController *c, double t, ADInterp &ip)
{
  if (c->times.empty()) return false;
  if (t <= c->times.front())
  {
    ip.at_start = true;
    ip.j = 0;
    return true;
  }
  if (t >= c->times.back())
  {
    ip.at_end = true;
    ip.j = (int)c->times.size() - 1;
    return true;
  }
  ip.j = 0;
  if (!ad_bracket(c, t, ip.j)) return false;
  const int nr = (int)c->times.size();
  ip.j1 = ip.j + 1;
  if (ip.j1 >= nr) ip.j1 = nr - 1;
  const double t0 = c->times[ip.j], t1 = c->times[ip.j1];
  const double den = t1 - t0;
  ip.wl = (std::fabs(den) > 1e-300) ? (t - t0) / den : 0.0;
  ip.idx[0] = ip.j - 1;
  ip.idx[1] = ip.j;
  ip.idx[2] = ip.j1;
  ip.idx[3] = ip.j + 2;
  ip.cubic_ok = (ip.j - 1 >= 0 && ip.j + 2 < nr);
  if (ip.cubic_ok)
  {
    for (int a = 0; a < 4 && ip.cubic_ok; ++a)
      for (int b = a + 1; b < 4; ++b)
        if (c->times[ip.idx[a]] == c->times[ip.idx[b]]) ip.cubic_ok = false;
    if (ip.cubic_ok)
      for (int a = 0; a < 4; ++a)
      {
        double w = 1.0;
        for (int b = 0; b < 4; ++b)
          if (a != b)
            w *= (t - c->times[ip.idx[b]]) /
                 (c->times[ip.idx[a]] - c->times[ip.idx[b]]);
        ip.wc[a] = w;
      }
  }
  return true;
}

static bool ad_state_at_prepared(const ADController *c, const ADInterp &ip,
                                 int i, double z[6])
{
  if (ip.at_start || ip.at_end)
  {
    const int j = ip.j;
    if (!c->alive[(size_t)j * c->npar + i]) return false;
    for (int k = 0; k < 6; ++k)
      z[k] = c->states[((size_t)j * c->npar + i) * 6 + k];
    return true;
  }
  const bool a0 = c->alive[(size_t)ip.j * c->npar + i] != 0;
  const bool a1 = c->alive[(size_t)ip.j1 * c->npar + i] != 0;
  if (!a0 || !a1) return false;
  if (ip.cubic_ok)
  {
    bool all_alive = true;
    for (int a = 0; a < 4; ++a)
      if (!c->alive[(size_t)ip.idx[a] * c->npar + i]) { all_alive = false; break; }
    if (all_alive)
    {
      for (int k = 0; k < 6; ++k)
      {
        double val = 0.0;
        for (int a = 0; a < 4; ++a)
          val += ip.wc[a] * c->states[((size_t)ip.idx[a] * c->npar + i) * 6 + k];
        z[k] = val;
      }
      return true;
    }
  }
  for (int k = 0; k < 6; ++k)
  {
    const double v0 = c->states[((size_t)ip.j * c->npar + i) * 6 + k];
    const double v1 = c->states[((size_t)ip.j1 * c->npar + i) * 6 + k];
    z[k] = v0 + ip.wl * (v1 - v0);
  }
  return true;
}

// Pair derivatives for spacecharge3D.  Fpos/Fmom are the momentum-force
// derivatives of the target wrt the source position/momentum, in the form
// dF_target_momentum[a]/d(source[b]).
static void ad_sc3d_pair_matrices(const double pt[3], double Gt,
                                  double qt, double mt,
                                  const double d[3], const double ps[3],
                                  double Gs, double Qs, double eps2,
                                  AdSc3dPairDerivs &pd,
                                  double Fpos[3][3], double Fmom[3][3])
{
  ad_sc3d_pair_derivs(d, ps, Gs, Qs, eps2, pd);
  for (int b = 0; b < 3; ++b)
  {
    double dEpos[3] = {
      -pd.dEdd[0][b], -pd.dEdd[1][b], -pd.dEdd[2][b]
    };
    double dBpos[3] = {
      -pd.dBdd[0][b], -pd.dBdd[1][b], -pd.dBdd[2][b]
    };
    double dF[6];
    ad_force_param_derivative(pt, Gt, qt, mt, dEpos, dBpos, dF);
    for (int a = 0; a < 3; ++a) Fpos[a][b] = dF[3 + a];

    double dEmom[3] = {
      pd.dEdp[0][b], pd.dEdp[1][b], pd.dEdp[2][b]
    };
    double dBmom[3] = {
      pd.dBdp[0][b], pd.dBdp[1][b], pd.dBdp[2][b]
    };
    ad_force_param_derivative(pt, Gt, qt, mt, dEmom, dBmom, dF);
    for (int a = 0; a < 3; ++a) Fmom[a][b] = dF[3 + a];
  }
}

static void ad_init_forward(ADController *c, struct odeinfo *oi, double t)
{
  c->traj_fp = std::fopen(c->traj_path.c_str(), "wb");
  if (!c->traj_fp)
    gpterror("ad: cannot open trajectory file '%s' for writing\n",
             c->traj_path.c_str());
  ad_write_header(c, c->traj_fp);

  if (c->npar > 0)
  {
    const int ncols = c->coupled ? 6 * c->npar : 6;
    c->ncols = ncols;
    const int total = 6 * c->npar * ncols;
    const int rc = odeaddvar(oi, total, &c->offset_state);
    if (rc) gpterror("ad: odeaddvar failed for state tangents\n");
    if (c->coupled)
    {
      // Coupled N-body map: one tangent vector per global initial canonical
      // coordinate.  Columns are ordered (particle, local component).
      for (int col = 0; col < ncols; ++col)
      {
        const int ip = col / 6;
        const int a = col % 6;
        const double r0[3] = {
          oi->x[c->odeoffs[ip] + 0],
          oi->x[c->odeoffs[ip] + 1],
          oi->x[c->odeoffs[ip] + 2]
        };
        double A0[3], dA0[3][3];
        ad_A_grad(r0, pars[ip].tstart, A0, dA0);
        const double kfac = c->qpar[ip] / (c->mpar[ip] * gpt_c);
        double v[6] = {0,0,0,0,0,0};
#if AD_RAW_TANGENT
        v[a] = 1.0;
#else
        if (a < 3)
        {
          v[a] = 1.0;
          for (int k = 0; k < 3; ++k) v[3 + k] = -kfac * dA0[k][a];
        }
        else
        {
          v[a] = 1.0;
        }
#endif
        for (int i = 0; i < c->npar; ++i)
          for (int k = 0; k < 6; ++k)
            oi->x[c->offset_state + (i * ncols + col) * 6 + k] =
                (i == ip ? v[k] : 0.0);
      }
    }
    else
    {
      for (int i = 0; i < c->npar; ++i)
      {
        // Integrate the tangent equations in canonical variables.  GPT's GB is
        // the mechanical momentum; the canonical momentum is
        // P = GB + (q/(m c)) A.  Starting from T0^{-1} e_a and applying Tf at
        // the end gives the canonical transport Jacobian.
        const double r0[3] = {
          oi->x[c->odeoffs[i] + 0],
          oi->x[c->odeoffs[i] + 1],
          oi->x[c->odeoffs[i] + 2]
        };
        double A0[3], dA0[3][3];
        ad_A_grad(r0, pars[i].tstart, A0, dA0);
        const double kfac = c->qpar[i] / (c->mpar[i] * gpt_c);
        for (int a = 0; a < 6; ++a)
        {
          double v[6] = {0,0,0,0,0,0};
#if AD_RAW_TANGENT
          v[a] = 1.0;
#else
          if (a < 3)
          {
            v[a] = 1.0;
            for (int k = 0; k < 3; ++k) v[3 + k] = -kfac * dA0[k][a];
          }
          else
          {
            v[a] = 1.0;
          }
#endif
          for (int k = 0; k < 6; ++k)
            oi->x[c->offset_state + (i * 6 + a) * 6 + k] = v[k];
        }
      }
    }
  }

  // Initial time slice.  Use tstart to decide who is present at t=0.
  c->last_t = t;
  ad_write_record(c, c->traj_fp, t, oi->x.data());
}

static void ad_init_adjoint(ADController *c, struct odeinfo *oi)
{
  if (!ad_load_trajectory(c))
    gpterror("ad: cannot read forward trajectory '%s'\n", c->traj_path.c_str());
  if (!ad_load_seed(c))
    gpterror("ad: cannot read adjoint seed '%s'\n", c->aux_path.c_str());
  if (c->coupled)
  {
    if (c->npar > AD_MAX_SPACECHARGE_PARTICLES)
      gpterror("ad: N-body space-charge adjoint supports at most %d particles "
               "(got %d)", AD_MAX_SPACECHARGE_PARTICLES, c->npar);
    c->adj_par_idx.assign((size_t)c->npar, -1);
    for (int i = 0; i < c->npar; ++i)
    {
      for (int k = 0; k < (int)pars.size(); ++k)
        if (pars[k].ID == c->pids[i])
        {
          c->adj_par_idx[i] = k;
          break;
        }
      if (c->adj_par_idx[i] < 0)
        gpterror("ad: cannot map forward particle ID %d to the adjoint deck",
                 c->pids[i]);
    }
  }

  // Make the simulation stop at the forward final time.  The Python driver
  // also writes tmax=T into the adjoint deck; this is a safety net.
  symbol *sym = gptlookup("tmax");
  if (sym && sym->type == GPTTYPE_DOUBLE)
    sym->u.val = c->T;
  else
    gptinstalldouble("tmax", c->T);

  const int total = 6 * c->npar;
  int rc = odeaddvar(oi, total, &c->offset_costate);
  if (rc) gpterror("ad: odeaddvar failed for adjoint costates\n");
  for (int i = 0; i < c->npar; ++i)
    for (int k = 0; k < 6; ++k)
      oi->x[c->offset_costate + i * 6 + k] =
          c->seed[(size_t)i * 6 + k];

  if (c->nparams > 0)
  {
    rc = odeaddvar(oi, c->nparams, &c->offset_grad);
    if (rc) gpterror("ad: odeaddvar failed for gradient accumulator\n");
    for (int g = 0; g < c->nparams; ++g) oi->x[c->offset_grad + g] = 0.0;
  }
}


static void ad_write_base_canonical(ADController *c)
{
  if (c->aux_path.empty()) return;
  FILE *f = std::fopen(c->aux_path.c_str(), "w");
  if (!f)
  {
    gptwarning("ad: cannot write base canonical file '%s'\n",
               c->aux_path.c_str());
    return;
  }
  std::fprintf(f, "# GPT AD base canonical transform K\n");
  std::fprintf(f, "npar %d\n", c->npar);
  std::fprintf(f, "T %.17g\n", c->last_t);
  for (int i = 0; i < c->npar; ++i)
  {
    double r[3] = {0, 0, 0};
    if ((int)c->last_states.size() >= 6 * (i + 1))
      for (int k = 0; k < 3; ++k)
        r[k] = c->last_states[(size_t)i * 6 + k];
    double A[3], dAdr[3][3];
    ad_A_grad(r, c->last_t, A, dAdr);
    const double kfac = (c->mpar[i] != 0.0)
        ? c->qpar[i] / (c->mpar[i] * gpt_c) : 0.0;
    std::fprintf(f, "%d", i);
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        std::fprintf(f, " %.17g", kfac * dAdr[a][b]);
    std::fprintf(f, "\n");
  }
  std::fclose(f);
}

static void ad_init_base(ADController *c, struct odeinfo *oi, double t)
{
  c->traj_fp = std::fopen(c->traj_path.c_str(), "wb");
  if (!c->traj_fp)
    gpterror("ad: cannot open base trajectory file '%s' for writing\n",
             c->traj_path.c_str());
  ad_write_header(c, c->traj_fp);
  c->last_states.assign((size_t)6 * c->npar, 0.0);
  for (int i = 0; i < c->npar; ++i)
    if (pars[i].alive)
      for (int k = 0; k < 6; ++k)
        c->last_states[(size_t)i * 6 + k] = oi->x[pars[i].odeoff + k];
  ad_write_record(c, c->traj_fp, t, oi->x.data());
  c->last_t = t;
}

static void ad_init_reverse(ADController *c, struct odeinfo *oi)
{
  if (!ad_load_trajectory(c))
    gpterror("ad: cannot read base trajectory '%s' for reverse mode\n",
             c->traj_path.c_str());
  if (c->reverse_eps <= 0.0)
    gpterror("ad: reverse perturbation epsilon must be positive\n");
  if ((int)pars.size() != c->npar)
    gpterror("ad: reverse deck has %d particles but base trajectory has %d\n",
             (int)pars.size(), c->npar);
  c->adj_par_idx.assign((size_t)c->npar, -1);
  for (int i = 0; i < c->npar; ++i)
  {
    for (int k = 0; k < (int)pars.size(); ++k)
      if (pars[k].ID == c->pids[i]) { c->adj_par_idx[i] = k; break; }
    if (c->adj_par_idx[i] < 0)
      gpterror("ad: cannot map base particle ID %d to the reverse deck",
               c->pids[i]);
  }
  symbol *sym = gptlookup("tmax");
  if (sym && sym->type == GPTTYPE_DOUBLE)
    sym->u.val = c->T;
  else
    gptinstalldouble("tmax", c->T);

  if (c->nparams > 0)
  {
    const int rc = odeaddvar(oi, c->nparams, &c->offset_grad);
    if (rc) gpterror("ad: odeaddvar failed for reverse gradient accumulator\n");
    for (int g = 0; g < c->nparams; ++g)
      oi->x[c->offset_grad + g] = 0.0;
  }
}

static void ad_reverse_fpr(double t, const double *x, double *p,
                           ADController *c)
{
  if (c->offset_grad < 0 || c->nparams <= 0) return;
  const double tbase = c->T - t;
  const int N = c->npar;
  ADInterp interp;
  const bool interp_ok = ad_interp_prepare(c, tbase, interp);
  std::vector<double> gradsum((size_t)c->nparams, 0.0);

#pragma omp parallel num_threads(gptCPUs) if(gptCPUs>1 && N>8)
  {
    std::vector<double> local_g((size_t)c->nparams, 0.0);
    std::vector<double> dEdp_g((size_t)c->nparams * 3, 0.0);
    std::vector<double> dBdp_g((size_t)c->nparams * 3, 0.0);
#pragma omp for schedule(static)
    for (int i = 0; i < N; ++i)
    {
      const int k = c->adj_par_idx[i];
      if (k < 0 || !pars[k].alive) continue;
      if (tbase < c->tstart[i] - 1e-30) continue;
      double zb[6];
      if (!interp_ok || !ad_state_at_prepared(c, interp, i, zb)) continue;
      const double *uc = x + pars[k].odeoff;

      double wr[3], wp[3];
      for (int a = 0; a < 3; ++a)
      {
        wr[a] = (uc[a] - zb[a]) / c->reverse_eps;
        wp[a] = (-uc[3 + a] - zb[3 + a]) / c->reverse_eps;
      }

      double A[3], dAdr[3][3];
      ad_A_grad(zb, tbase, A, dAdr);
      const double kfac = (c->mpar[i] != 0.0)
          ? c->qpar[i] / (c->mpar[i] * gpt_c) : 0.0;
      double K[3][3];
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) K[a][b] = kfac * dAdr[a][b];

      double mu[6];
      for (int a = 0; a < 3; ++a)
      {
        double rho = 0.0;
        for (int b = 0; b < 3; ++b)
          rho += (K[a][b] - K[b][a]) * wr[b];
        mu[a] = -rho - wp[a];
        mu[3 + a] = wr[a];
      }

      std::fill(dEdp_g.begin(), dEdp_g.end(), 0.0);
      std::fill(dBdp_g.begin(), dBdp_g.end(), 0.0);
      for (ADProvider *pr : ad_provider_list())
      {
        double Ew[3], Bw[3], dEdr_w[3][3], dBdr_w[3][3];
        double dEdp_p[AD_MAX_LOCAL_PARAMS][3], dBdp_p[AD_MAX_LOCAL_PARAMS][3];
        ad_eval_wcs_full(pr, zb, tbase, Ew, Bw, dEdr_w, dBdr_w,
                         dEdp_p, dBdp_p);
        for (int j = 0; j < pr->nlocal; ++j)
        {
          const int g = ad_param_global(pr, j);
          if (g < 0 || g >= c->nparams) continue;
          for (int a = 0; a < 3; ++a)
          {
            dEdp_g[(size_t)g * 3 + a] += dEdp_p[j][a];
            dBdp_g[(size_t)g * 3 + a] += dBdp_p[j][a];
          }
        }
      }

      const double pvec[3] = {zb[3], zb[4], zb[5]};
      const double Gb = std::sqrt(1.0 + pvec[0]*pvec[0] +
                                       pvec[1]*pvec[1] + pvec[2]*pvec[2]);
      for (int g = 0; g < c->nparams; ++g)
      {
        double dF[6];
        ad_force_param_derivative(pvec, Gb, c->qpar[i], c->mpar[i],
                                  &dEdp_g[(size_t)g * 3],
                                  &dBdp_g[(size_t)g * 3], dF);
        double dot = 0.0;
        for (int a = 0; a < 6; ++a) dot += mu[a] * dF[a];
        local_g[(size_t)g] += dot;
      }
    }
#pragma omp critical
    for (int g = 0; g < c->nparams; ++g)
      gradsum[(size_t)g] += local_g[(size_t)g];
  }
  for (int g = 0; g < c->nparams; ++g)
    p[c->offset_grad + g] = gradsum[(size_t)g];
}

static void ad_ini(double t, double dt, struct odeinfo *oi, ADController *c)
{
  (void)dt;
  if (c->initialized) return;
  c->initialized = true;
  c->coupled = ad_spacecharge_active();
  c->npar = (int)pars.size();
  if (c->npar <= 0) c->npar = numpar;
  if (c->npar <= 0)
    gpterror("ad: no particles present at the first simulation step\n");
  if (c->coupled && c->mode == "forward" &&
      c->npar > AD_MAX_SPACECHARGE_PARTICLES)
    gpterror("ad: N-body space-charge adjoint supports at most %d particles "
             "(got %d)", AD_MAX_SPACECHARGE_PARTICLES, c->npar);

  ad_resolve_selectors(c);
  ad_allocate_buffers(c->npar);

  if (c->mode == "forward" || c->mode == "base")
  {
    c->odeoffs.resize(c->npar);
    c->qpar.resize(c->npar);
    c->mpar.resize(c->npar);
    for (int i = 0; i < c->npar; ++i)
    {
      c->odeoffs[i] = pars[i].odeoff;
      c->qpar[i] = pars[i].q;
      c->mpar[i] = pars[i].m;
    }
    if (c->mode == "base") ad_init_base(c, oi, t);
    else ad_init_forward(c, oi, t);
  }
  else if (c->mode == "reverse")
    ad_init_reverse(c, oi);
  else
    ad_init_adjoint(c, oi);
}

static void ad_forward_fpr(double t, const double *x, double *p,
                           ADController *c)
{
  (void)t;
  if (!c->initialized || c->npar <= 0) return;
  if (c->coupled)
  {
    const int N = c->npar;
    const int ncols = c->ncols;
    const bool sc3d = ad_spacecharge_model() == AdScModel::Relativistic;
#ifdef AD_OMP_FORWARD
#pragma omp parallel for schedule(static) num_threads(gptCPUs) if(gptCPUs>1 && N>8)
#endif
    for (int i = 0; i < N; ++i)
    {
      const int base_i = c->offset_state + i * ncols * 6;
      if (!pars[i].alive)
      {
        for (int k = 0; k < ncols * 6; ++k) p[base_i + k] = 0.0;
        continue;
      }

      const double *z = x + pars[i].odeoff;
      const double pvec[3] = {z[3], z[4], z[5]};
      const double G = std::sqrt(1.0 + pvec[0]*pvec[0] +
                                      pvec[1]*pvec[1] +
                                      pvec[2]*pvec[2]);
      double dEdr[3][3], dBdr[3][3];
      for (int r = 0; r < 3; ++r)
        for (int cc = 0; cc < 3; ++cc) dEdr[r][cc] = dBdr[r][cc] = 0.0;
      for (ADProvider *pr : ad_provider_list())
        ad_accumulate_spatial(pr, i, dEdr, dBdr);

      if (sc3d)
      {
        for (int j = 0; j < N; ++j)
        {
          if (j == i || !pars[j].alive) continue;
          const double Qj = pars[j].n * pars[j].q;
          if (Qj == 0.0) continue;
          const double *zj = x + pars[j].odeoff;
          const double ps[3] = {zj[3], zj[4], zj[5]};
          const double Gs = std::sqrt(1.0 + ps[0]*ps[0] +
                                           ps[1]*ps[1] + ps[2]*ps[2]);
          const double d[3] = {
            z[0] - zj[0], z[1] - zj[1], z[2] - zj[2]
          };
          AdSc3dPairDerivs pd;
          ad_sc3d_pair_derivs(d, ps, Gs, Qj, pars[j].r2, pd);
          for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
            {
              dEdr[a][b] += pd.dEdd[a][b];
              dBdr[a][b] += pd.dBdd[a][b];
            }
        }
      }

      double J[6][6];
      // pars[i].WE/WB contain the total force (the classic space-charge
      // element adds only an electric field).  E itself does not appear in
      // the Jacobian; dB/dr and dE/dr below are the external-field pieces,
      // and the pairwise softened-Coulomb term is added explicitly.
      ad_force_jacobian(pvec, G, pars[i].q, pars[i].m,
                        pars[i].WE, pars[i].WB, dEdr, dBdr, J);
      const double Ci = ad_sc_target_coeff(i);
      if (!sc3d)
      {
        for (int j = 0; j < N; ++j)
        {
          if (j == i || !ad_sc_source_valid(j)) continue;
          const double *zj = x + pars[j].odeoff;
          const double d[3] = {
            z[0] - zj[0], z[1] - zj[1], z[2] - zj[2]
          };
          double K[3][3];
          ad_sc_pair_k(d, pars[j].r2, K);
          const double fac = Ci * ad_sc_source_charge(j);
          for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
              J[3 + a][b] += fac * K[a][b];
        }
      }

      // Diagonal block first.
      for (int col = 0; col < ncols; ++col)
      {
        const double *vi = x + base_i + col * 6;
        double w[6];
        ad_matvec6(J, vi, w);
        for (int k = 0; k < 6; ++k) p[base_i + col * 6 + k] = w[k];
      }

      // Off-diagonal N-body coupling: target i's momentum rows depend on
      // source j's position block.
      for (int j = 0; j < N; ++j)
      {
        if (j == i || !ad_sc_source_valid(j)) continue;
        const double *zj = x + pars[j].odeoff;
        const double d[3] = {
          z[0] - zj[0], z[1] - zj[1], z[2] - zj[2]
        };
        const int base_j = c->offset_state + j * ncols * 6;
        if (sc3d)
        {
          const double ps[3] = {zj[3], zj[4], zj[5]};
          const double Gs = std::sqrt(1.0 + ps[0]*ps[0] +
                                           ps[1]*ps[1] + ps[2]*ps[2]);
          const double Qj = pars[j].n * pars[j].q;
          AdSc3dPairDerivs pd;
          double Fpos[3][3], Fmom[3][3];
          ad_sc3d_pair_matrices(pvec, G, pars[i].q, pars[i].m,
                                d, ps, Gs, Qj, pars[j].r2,
                                pd, Fpos, Fmom);
          for (int col = 0; col < ncols; ++col)
          {
            const double *vj = x + base_j + col * 6;
            double *out = p + base_i + col * 6;
            for (int a = 0; a < 3; ++a)
              for (int b = 0; b < 3; ++b)
                out[3 + a] += Fpos[a][b] * vj[b]
                              + Fmom[a][b] * vj[3 + b];
          }
        }
        else
        {
          double K[3][3];
          ad_sc_pair_k(d, pars[j].r2, K);
          const double fac = -Ci * ad_sc_source_charge(j);
          for (int col = 0; col < ncols; ++col)
          {
            const double *vj = x + base_j + col * 6;
            double *out = p + base_i + col * 6;
            for (int a = 0; a < 3; ++a)
            {
              double s = 0.0;
              for (int b = 0; b < 3; ++b) s += K[a][b] * vj[b];
              out[3 + a] += fac * s;
            }
          }
        }
      }
    }
    return;
  }

#ifdef AD_OMP_FORWARD
#pragma omp parallel for schedule(static) num_threads(gptCPUs) if(gptCPUs>1 && c->npar>64)
#endif
  for (int i = 0; i < c->npar; ++i)
  {
    const bool al = pars[i].alive;
    if (!al)
    {
      for (int a = 0; a < 6; ++a)
        for (int k = 0; k < 6; ++k)
          p[c->offset_state + i * 36 + a * 6 + k] = 0.0;
      continue;
    }

    const double *z = x + pars[i].odeoff;
    const double pvec[3] = {z[3], z[4], z[5]};
    const double G = std::sqrt(1.0 + pvec[0]*pvec[0] +
                                    pvec[1]*pvec[1] +
                                    pvec[2]*pvec[2]);
    double dEdr[3][3], dBdr[3][3];
    for (int r = 0; r < 3; ++r)
      for (int cc = 0; cc < 3; ++cc) dEdr[r][cc] = dBdr[r][cc] = 0.0;
    for (ADProvider *pr : ad_provider_list())
      ad_accumulate_spatial(pr, i, dEdr, dBdr);

    double J[6][6];
    ad_force_jacobian(pvec, G, pars[i].q, pars[i].m,
                      pars[i].WE, pars[i].WB, dEdr, dBdr, J);
    for (int a = 0; a < 6; ++a)
    {
      double v[6], w[6];
      for (int k = 0; k < 6; ++k)
        v[k] = x[c->offset_state + i * 36 + a * 6 + k];
      ad_matvec6(J, v, w);
      for (int k = 0; k < 6; ++k)
        p[c->offset_state + i * 36 + a * 6 + k] = w[k];
    }
  }
}

static void ad_adjoint_fpr_coupled(double t, const double *x, double *p,
                                    ADController *c)
{
  const double tbase = c->T - t;
  const int N = c->npar;
  const int ncols = c->ncols;
  (void)ncols;
  const bool sc3d = ad_spacecharge_model() == AdScModel::Relativistic;

  // Interpolate the base state of every particle once.  The N-body costate
  // coupling needs all partners at the same time.
  c->zbase.assign((size_t)N * 6, 0.0);
  c->zalive.assign((size_t)N, 0);
  ADInterp interp;
  const bool interp_ok = ad_interp_prepare(c, tbase, interp);
  for (int i = 0; i < N; ++i)
  {
    if (tbase < c->tstart[i] - 1e-30) continue;
    double z[6];
    if (!interp_ok || !ad_state_at_prepared(c, interp, i, z)) continue;
    for (int k = 0; k < 6; ++k) c->zbase[(size_t)i * 6 + k] = z[k];
    c->zalive[(size_t)i] = 1;
  }

  std::vector<double> gradsum((size_t)c->nparams, 0.0);
#pragma omp parallel num_threads(gptCPUs) if(gptCPUs>1 && N>8)
  {
    std::vector<double> local_g((size_t)c->nparams, 0.0);
    std::vector<double> dEdp_g((size_t)c->nparams * 3, 0.0);
    std::vector<double> dBdp_g((size_t)c->nparams * 3, 0.0);
#pragma omp for schedule(static)
    for (int i = 0; i < N; ++i)
    {
      double lam[6] = {0,0,0,0,0,0};
      for (int k = 0; k < 6; ++k)
        lam[k] = x[c->offset_costate + i * 6 + k];

      if (!c->zalive[(size_t)i])
      {
        for (int k = 0; k < 6; ++k) p[c->offset_costate + i * 6 + k] = 0.0;
        continue;
      }
      const double *zi = &c->zbase[(size_t)i * 6];
      const double pvec[3] = {zi[3], zi[4], zi[5]};
      const double G = std::sqrt(1.0 + pvec[0]*pvec[0] +
                                      pvec[1]*pvec[1] +
                                      pvec[2]*pvec[2]);

      double Ew[3] = {0,0,0}, Bw[3] = {0,0,0};
      double dEdr_w[3][3], dBdr_w[3][3];
      for (int r = 0; r < 3; ++r)
        for (int cc = 0; cc < 3; ++cc) dEdr_w[r][cc] = dBdr_w[r][cc] = 0.0;
      std::fill(dEdp_g.begin(), dEdp_g.end(), 0.0);
      std::fill(dBdp_g.begin(), dBdp_g.end(), 0.0);

      for (ADProvider *pr : ad_provider_list())
      {
        double Ep[3], Bp[3];
        double dEdr_p[3][3], dBdr_p[3][3];
        double dEdp_p[AD_MAX_LOCAL_PARAMS][3], dBdp_p[AD_MAX_LOCAL_PARAMS][3];
        ad_eval_wcs_full(pr, zi, tbase, Ep, Bp, dEdr_p, dBdr_p,
                         dEdp_p, dBdp_p);
        for (int cc = 0; cc < 3; ++cc) { Ew[cc] += Ep[cc]; Bw[cc] += Bp[cc]; }
        for (int r = 0; r < 3; ++r)
          for (int cc = 0; cc < 3; ++cc)
          {
            dEdr_w[r][cc] += dEdr_p[r][cc];
            dBdr_w[r][cc] += dBdr_p[r][cc];
          }
        for (int j = 0; j < pr->nlocal; ++j)
        {
          const int g = ad_param_global(pr, j);
          if (g < 0 || g >= c->nparams) continue;
          for (int cc = 0; cc < 3; ++cc)
          {
            dEdp_g[(size_t)g * 3 + cc] += dEdp_p[j][cc];
            dBdp_g[(size_t)g * 3 + cc] += dBdp_p[j][cc];
          }
        }
      }

      if (sc3d)
      {
        for (int k = 0; k < N; ++k)
        {
          if (k == i || !c->zalive[(size_t)k]) continue;
          const int pk = c->adj_par_idx[k];
          if (pk < 0) continue;
          const double Qk = pars[pk].n * pars[pk].q;
          if (Qk == 0.0) continue;
          const double *zk = &c->zbase[(size_t)k * 6];
          const double ps[3] = {zk[3], zk[4], zk[5]};
          const double Gs = std::sqrt(1.0 + ps[0]*ps[0] +
                                           ps[1]*ps[1] + ps[2]*ps[2]);
          const double d[3] = {
            zi[0] - zk[0], zi[1] - zk[1], zi[2] - zk[2]
          };
          AdSc3dPairDerivs pd;
          ad_sc3d_pair_derivs(d, ps, Gs, Qk, pars[pk].r2, pd);
          for (int cc = 0; cc < 3; ++cc)
          {
            Ew[cc] += pd.E[cc];
            Bw[cc] += pd.B[cc];
          }
          for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
            {
              dEdr_w[a][b] += pd.dEdd[a][b];
              dBdr_w[a][b] += pd.dBdd[a][b];
            }
        }
      }

      double J[6][6];
      ad_force_jacobian(pvec, G, c->qpar[i], c->mpar[i],
                        Ew, Bw, dEdr_w, dBdr_w, J);

      // Diagonal space-charge coupling: dF_i/dr_i.
      const int pi = c->adj_par_idx[i];
      const double Ci = c->qpar[i] / (c->mpar[i] * gpt_c) * ad_sc_ffac();
      if (!sc3d)
      {
        for (int k = 0; k < N; ++k)
        {
          if (k == i || !c->zalive[(size_t)k]) continue;
          const int pk = c->adj_par_idx[k];
          if (pk < 0) continue;
          const double Qk = pars[pk].n * pars[pk].q;
          if (Qk == 0.0) continue;
          const double *zk = &c->zbase[(size_t)k * 6];
          const double d[3] = {
            zi[0] - zk[0], zi[1] - zk[1], zi[2] - zk[2]
          };
          double K[3][3];
          ad_sc_pair_k(d, pars[pk].r2, K);
          const double fac = Ci * Qk;
          for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
              J[3 + a][b] += fac * K[a][b];
        }
      }

      double dlam[6];
      ad_matTvec6(J, lam, dlam);

      // Off-diagonal costate coupling: sum_{j!=i} (dF_j/dr_i)^T lambda_j.
      // Here i is the source coordinate and j is the target particle.  The
      // softened radius belongs to the source i.
      const double Qi = (pi >= 0) ? pars[pi].n * pars[pi].q : 0.0;
      const double eps_i = (pi >= 0) ? pars[pi].r2 : 0.0;
      if (Qi != 0.0)
      {
        if (sc3d)
        {
          const double psrc[3] = {zi[3], zi[4], zi[5]};
          const double Gsrc = std::sqrt(1.0 + psrc[0]*psrc[0] +
                                             psrc[1]*psrc[1] + psrc[2]*psrc[2]);
          for (int j = 0; j < N; ++j)
          {
            if (j == i || !c->zalive[(size_t)j]) continue;
            const double *zj = &c->zbase[(size_t)j * 6];
            const double pt[3] = {zj[3], zj[4], zj[5]};
            const double Gt = std::sqrt(1.0 + pt[0]*pt[0] +
                                             pt[1]*pt[1] + pt[2]*pt[2]);
            const double d[3] = {
              zj[0] - zi[0], zj[1] - zi[1], zj[2] - zi[2]
            };
            AdSc3dPairDerivs pd;
            double Fpos[3][3], Fmom[3][3];
            ad_sc3d_pair_matrices(pt, Gt, c->qpar[j], c->mpar[j],
                                  d, psrc, Gsrc, Qi, eps_i,
                                  pd, Fpos, Fmom);
            double lamj[6];
            for (int k = 0; k < 6; ++k)
              lamj[k] = x[c->offset_costate + j * 6 + k];
            for (int b = 0; b < 3; ++b)
            {
              double spos = 0.0, smom = 0.0;
              for (int a = 0; a < 3; ++a)
              {
                spos += Fpos[a][b] * lamj[3 + a];
                smom += Fmom[a][b] * lamj[3 + a];
              }
              dlam[b] += spos;
              dlam[3 + b] += smom;
            }
          }
        }
        else
        {
          for (int j = 0; j < N; ++j)
          {
            if (j == i || !c->zalive[(size_t)j]) continue;
            const double Cj = c->qpar[j] / (c->mpar[j] * gpt_c) * ad_sc_ffac();
            if (Cj == 0.0) continue;
            const double *zj = &c->zbase[(size_t)j * 6];
            const double d[3] = {
              zi[0] - zj[0], zi[1] - zj[1], zi[2] - zj[2]
            };
            double K[3][3];
            ad_sc_pair_k(d, eps_i, K);
            double lamj[6];
            for (int k = 0; k < 6; ++k)
              lamj[k] = x[c->offset_costate + j * 6 + k];
            const double fac = -Cj * Qi;
            for (int a = 0; a < 3; ++a)
            {
              double s = 0.0;
              for (int b = 0; b < 3; ++b) s += K[a][b] * lamj[3 + b];
              dlam[a] += fac * s;
            }
          }
        }
      }

      for (int k = 0; k < 6; ++k) p[c->offset_costate + i * 6 + k] = dlam[k];

      for (int g = 0; g < c->nparams; ++g)
      {
        double dF[6];
        ad_force_param_derivative(pvec, G, c->qpar[i], c->mpar[i],
                                  &dEdp_g[(size_t)g * 3],
                                  &dBdp_g[(size_t)g * 3], dF);
        double dot = 0.0;
        for (int k = 0; k < 6; ++k) dot += lam[k] * dF[k];
        local_g[(size_t)g] += dot;
      }
    }
#pragma omp critical
    for (int g = 0; g < c->nparams; ++g)
      gradsum[(size_t)g] += local_g[(size_t)g];
  }

  if (c->offset_grad >= 0)
    for (int g = 0; g < c->nparams; ++g)
      p[c->offset_grad + g] = gradsum[(size_t)g];
}

static void ad_adjoint_fpr(double t, const double *x, double *p,
                           ADController *c)
{
  if (!c->initialized || c->npar <= 0) return;
  if (c->coupled)
  {
    ad_adjoint_fpr_coupled(t, x, p, c);
    return;
  }
  const double tbase = c->T - t;

  std::vector<double> gradsum((size_t)c->nparams, 0.0);
  ADInterp interp;
  const bool interp_ok = ad_interp_prepare(c, tbase, interp);
#pragma omp parallel num_threads(gptCPUs) if(gptCPUs>1 && c->npar>64)
  {
    std::vector<double> local_g((size_t)c->nparams, 0.0);
    std::vector<double> dEdp_g((size_t)c->nparams * 3, 0.0);
    std::vector<double> dBdp_g((size_t)c->nparams * 3, 0.0);
#pragma omp for schedule(static)
    for (int i = 0; i < c->npar; ++i)
    {
      double lam[6] = {0,0,0,0,0,0};
      for (int k = 0; k < 6; ++k)
        lam[k] = x[c->offset_costate + i * 6 + k];

      double z[6];
      if (tbase < c->tstart[i] - 1e-30 ||
          !interp_ok || !ad_state_at_prepared(c, interp, i, z))
      {
        for (int k = 0; k < 6; ++k)
          p[c->offset_costate + i * 6 + k] = 0.0;
        continue;
      }

      const double pvec[3] = {z[3], z[4], z[5]};
      const double G = std::sqrt(1.0 + pvec[0]*pvec[0] +
                                      pvec[1]*pvec[1] +
                                      pvec[2]*pvec[2]);

      double Ew[3] = {0,0,0}, Bw[3] = {0,0,0};
      double dEdr_w[3][3], dBdr_w[3][3];
      for (int r = 0; r < 3; ++r)
        for (int cc = 0; cc < 3; ++cc) dEdr_w[r][cc] = dBdr_w[r][cc] = 0.0;
      std::fill(dEdp_g.begin(), dEdp_g.end(), 0.0);
      std::fill(dBdp_g.begin(), dBdp_g.end(), 0.0);

      for (ADProvider *pr : ad_provider_list())
      {
        double Ep[3], Bp[3];
        double dEdr_p[3][3], dBdr_p[3][3];
        double dEdp_p[AD_MAX_LOCAL_PARAMS][3], dBdp_p[AD_MAX_LOCAL_PARAMS][3];
        ad_eval_wcs_full(pr, z, tbase, Ep, Bp, dEdr_p, dBdr_p,
                         dEdp_p, dBdp_p);
        for (int cc = 0; cc < 3; ++cc) { Ew[cc] += Ep[cc]; Bw[cc] += Bp[cc]; }
        for (int r = 0; r < 3; ++r)
          for (int cc = 0; cc < 3; ++cc)
          {
            dEdr_w[r][cc] += dEdr_p[r][cc];
            dBdr_w[r][cc] += dBdr_p[r][cc];
          }
        for (int j = 0; j < pr->nlocal; ++j)
        {
          const int g = ad_param_global(pr, j);
          if (g < 0 || g >= c->nparams) continue;
          for (int cc = 0; cc < 3; ++cc)
          {
            dEdp_g[(size_t)g * 3 + cc] += dEdp_p[j][cc];
            dBdp_g[(size_t)g * 3 + cc] += dBdp_p[j][cc];
          }
        }
      }

      double J[6][6];
      ad_force_jacobian(pvec, G, c->qpar[i], c->mpar[i],
                        Ew, Bw, dEdr_w, dBdr_w, J);
      double dlam[6];
      ad_matTvec6(J, lam, dlam);
      for (int k = 0; k < 6; ++k)
        p[c->offset_costate + i * 6 + k] = dlam[k];

      for (int g = 0; g < c->nparams; ++g)
      {
        double dF[6];
        ad_force_param_derivative(pvec, G, c->qpar[i], c->mpar[i],
                                  &dEdp_g[(size_t)g * 3],
                                  &dBdp_g[(size_t)g * 3], dF);
        double dot = 0.0;
        for (int k = 0; k < 6; ++k) dot += lam[k] * dF[k];
        local_g[(size_t)g] += dot;
      }
    }
#pragma omp critical
    for (int g = 0; g < c->nparams; ++g)
      gradsum[(size_t)g] += local_g[(size_t)g];
  }

  if (c->offset_grad >= 0)
    for (int g = 0; g < c->nparams; ++g)
      p[c->offset_grad + g] = gradsum[(size_t)g];
}

static void ad_reverse_fpr(double t, const double *x, double *p,
                           ADController *c);

static void ad_fpr(double t, const double *x, double *p, ADController *c)
{
  if (c->mode == "forward") ad_forward_fpr(t, x, p, c);
  else if (c->mode == "base") return;
  else if (c->mode == "reverse") ad_reverse_fpr(t, x, p, c);
  else ad_adjoint_fpr(t, x, p, c);
}

static void ad_end(double tstart, double tend, double dt,
                   const double *xstart, const double *xend,
                   ADController *c, void *stepinfo)
{
  (void)tstart; (void)dt; (void)xstart; (void)stepinfo;
  if (!c->initialized || !c->traj_fp) return;
  if (c->mode != "forward" && c->mode != "base") return;
  if (tend <= c->last_t) return;
  ad_write_record(c, c->traj_fp, tend, xend);
  if (c->mode == "base")
  {
    if ((int)c->last_states.size() != 6 * c->npar)
      c->last_states.assign((size_t)6 * c->npar, 0.0);
    for (int i = 0; i < c->npar; ++i)
    {
      if (!pars[i].alive) continue;
      for (int k2 = 0; k2 < 6; ++k2)
        c->last_states[(size_t)i * 6 + k2] =
            xend[pars[i].odeoff + k2];
    }
  }
}

static void ad_write_base_canonical(ADController *c);

static void ad_terminate(ADController *c)
{
  if (!c->initialized) return;
  if (c->mode == "forward")
  {
    ad_write_jacobian(c);
    if (c->traj_fp) { std::fclose(c->traj_fp); c->traj_fp = nullptr; }
  }
  else if (c->mode == "base")
  {
    ad_write_base_canonical(c);
    if (c->traj_fp) { std::fclose(c->traj_fp); c->traj_fp = nullptr; }
  }
  else
  {
    ad_write_gradient(c);
  }
}

static void ad_delete_controller(ADController *c)
{
  if (c->traj_fp) { std::fclose(c->traj_fp); c->traj_fp = nullptr; }
  delete c;
}

} // namespace

void ad_init(gptinit *init)
{
  const int n = gptgetargnum(init);
  if (n < 3)
    gpterror("Syntax: %s(\"forward\",traj,state,[selectors...]) or "
             "%s(\"adjoint\",traj,seed,grad,[selectors...])\n",
             gptgetname(init), gptgetname(init));
  ADController *c = new ADController();
  c->mode = ad_trim(gptgetargstring(init, 1));
  c->traj_path = gptgetargstring(init, 2);
  if (c->mode == "forward" || c->mode == "check" || c->mode == "base")
  {
    c->aux_path = gptgetargstring(init, 3);
    for (int i = 4; i <= n; ++i)
      c->selectors.push_back(gptgetargstring(init, i));
  }
  else if (c->mode == "adjoint")
  {
    if (n < 4)
      gpterror("Syntax: %s(\"adjoint\",traj,seed,grad,[selectors...])\n",
               gptgetname(init));
    c->aux_path = gptgetargstring(init, 3);
    c->grad_path = gptgetargstring(init, 4);
    for (int i = 5; i <= n; ++i)
      c->selectors.push_back(gptgetargstring(init, i));
  }
  else if (c->mode == "reverse")
  {
    if (n < 4)
      gpterror("Syntax: %s(\"reverse\",traj,grad,epsilon,[selectors...])\n",
               gptgetname(init));
    c->grad_path = gptgetargstring(init, 3);
    c->reverse_eps = std::strtod(gptgetargstring(init, 4), nullptr);
    for (int i = 5; i <= n; ++i)
      c->selectors.push_back(gptgetargstring(init, i));
  }
  else
  {
    gpterror("ad: unknown mode '%s' (use forward, check, adjoint, base or "
             "reverse)\n", c->mode.c_str());
  }
  ad_reverse_b_sign() = (c->mode == "reverse") ? -1.0 : 1.0;

  odeaddinifunction(ODEFNC_USR, ad_ini, c);
  odeaddfprfunction(ODEFNC_USR, ad_fpr, c);
  if (c->mode == "forward" || c->mode == "check" || c->mode == "base")
    odeaddendfunction(ODEFNC_USR, ad_end, c);
  gptaddmainfunction(GPTMAINFNC_TER, ad_terminate, c);
  gptaddmainfunction(GPTMAINFNC_EXT, ad_delete_controller, c);
}
