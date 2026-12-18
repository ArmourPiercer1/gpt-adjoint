#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

#include "ad_gpt.h"
#include "ad_runtime.h"
#include "ad_physics.h"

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
static void ad_A_grad(const double r[3], double t,
                      double A[3], double dAdr[3][3])
{
  static const double nodes[16] = {
    0.99470046749582497, 0.97228751153661630, 0.93281560119391593,
    0.87770220417750155, 0.80893812220132189, 0.72900838882861363,
    0.64080177538962946, 0.54750625491881877, 0.45249374508118129,
    0.35919822461037054, 0.27099161117138632, 0.19106187779867811,
    0.12229779582249850, 0.067184398806084122, 0.027712488463383700,
    0.0052995325041750307
  };
  static const double weights[16] = {
    0.013576229705877029, 0.031126761969323888, 0.047579255841246448,
    0.062314485627766973, 0.074797994408288410, 0.084578259697501282,
    0.091301707522461806, 0.094725305227534237, 0.094725305227534237,
    0.091301707522461806, 0.084578259697501282, 0.074797994408288410,
    0.062314485627766973, 0.047579255841246448, 0.031126761969323888,
    0.013576229705877029
  };
  for (int i = 0; i < 3; ++i)
  {
    A[i] = 0.0;
    for (int j = 0; j < 3; ++j) dAdr[i][j] = 0.0;
  }
  for (ADProvider *pr : ad_provider_list())
  {
    if (!pr->has_magnetic) continue;
    // Element-specific analytic vector potential (currently the point dipole).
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
    for (int q = 0; q < 16; ++q)
    {
      const double lam = nodes[q];
      const double w = weights[q];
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

static void ad_write_jacobian(ADController *c)
{
  if (c->aux_path.empty()) return;
  FILE *f = std::fopen(c->aux_path.c_str(), "wb");
  if (!f) { gptwarning("ad: cannot write state Jacobian file '%s'\n",
                        c->aux_path.c_str()); return; }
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
  std::fprintf(f, "# GPT continuous-adjoint gradient\n");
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

static void ad_init_forward(ADController *c, struct odeinfo *oi, double t)
{
  c->traj_fp = std::fopen(c->traj_path.c_str(), "wb");
  if (!c->traj_fp)
    gpterror("ad: cannot open trajectory file '%s' for writing\n",
             c->traj_path.c_str());
  ad_write_header(c, c->traj_fp);

  if (c->npar > 0)
  {
    const int total = 36 * c->npar;
    const int rc = odeaddvar(oi, total, &c->offset_state);
    if (rc) gpterror("ad: odeaddvar failed for state tangents\n");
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
          oi->x[c->offset_state + i * 36 + a * 6 + k] = v[k];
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

static void ad_ini(double t, double dt, struct odeinfo *oi, ADController *c)
{
  (void)dt;
  if (c->initialized) return;
  c->initialized = true;
  c->npar = (int)pars.size();
  if (c->npar <= 0) c->npar = numpar;
  if (c->npar <= 0)
    gpterror("ad: no particles present at the first simulation step\n");

  ad_resolve_selectors(c);
  ad_allocate_buffers(c->npar);

  if (c->mode == "forward")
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
    ad_init_forward(c, oi, t);
  }
  else
    ad_init_adjoint(c, oi);
}

static void ad_forward_fpr(double t, const double *x, double *p,
                           ADController *c)
{
  (void)t;
  if (!c->initialized || c->npar <= 0) return;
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

static void ad_adjoint_fpr(double t, const double *x, double *p,
                           ADController *c)
{
  if (!c->initialized || c->npar <= 0) return;
  const double tbase = c->T - t;

  std::vector<double> gradsum((size_t)c->nparams, 0.0);
  for (int i = 0; i < c->npar; ++i)
  {
    double lam[6] = {0,0,0,0,0,0};
    for (int k = 0; k < 6; ++k)
      lam[k] = x[c->offset_costate + i * 6 + k];

    double z[6];
    if (tbase < c->tstart[i] - 1e-30 ||
        !ad_state_at(c, i, tbase, z))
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
    std::vector<double> dEdp_g((size_t)c->nparams * 3, 0.0);
    std::vector<double> dBdp_g((size_t)c->nparams * 3, 0.0);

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
      gradsum[(size_t)g] += dot;
    }
  }

  if (c->offset_grad >= 0)
    for (int g = 0; g < c->nparams; ++g)
      p[c->offset_grad + g] = gradsum[(size_t)g];
}

static void ad_fpr(double t, const double *x, double *p, ADController *c)
{
  if (c->mode == "forward") ad_forward_fpr(t, x, p, c);
  else ad_adjoint_fpr(t, x, p, c);
}

static void ad_end(double tstart, double tend, double dt,
                   const double *xstart, const double *xend,
                   ADController *c, void *stepinfo)
{
  (void)tstart; (void)dt; (void)xstart; (void)stepinfo;
  if (!c->initialized || c->mode != "forward" || !c->traj_fp) return;
  if (tend <= c->last_t) return;
  ad_write_record(c, c->traj_fp, tend, xend);
}

static void ad_terminate(ADController *c)
{
  if (!c->initialized) return;
  if (c->mode == "forward")
  {
    ad_write_jacobian(c);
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
  if (c->mode == "forward" || c->mode == "check")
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
  else
  {
    gpterror("ad: unknown mode '%s' (use forward, check or adjoint)\n",
             c->mode.c_str());
  }

  odeaddinifunction(ODEFNC_USR, ad_ini, c);
  odeaddfprfunction(ODEFNC_USR, ad_fpr, c);
  if (c->mode == "forward" || c->mode == "check")
    odeaddendfunction(ODEFNC_USR, ad_end, c);
  gptaddmainfunction(GPTMAINFNC_TER, ad_terminate, c);
  gptaddmainfunction(GPTMAINFNC_EXT, ad_delete_controller, c);
}
