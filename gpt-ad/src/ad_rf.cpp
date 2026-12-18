#include <array>
#include <cmath>
#include <string>

#include "ad_gpt.h"
#include "ad_runtime.h"
#include "ad_physics.h"

// elem.h defines X/Y/Z and EX..BZ macros for GPT's particle fields.  The RF
// provider uses its own Jet names, so remove those macros.
#undef X
#undef Y
#undef Z
#undef BX
#undef BY
#undef BZ
#undef EX
#undef EY
#undef EZ

namespace {

constexpr int RF_NPARAM = AD_MAX_LOCAL_PARAMS;  // up to 6 scalar parameters
constexpr int RF_DUAL_N = 3 + RF_NPARAM;        // 3 spatial + parameters

// A larger dual number than ad::Jet: rectangular cavity modes expose five
// scalar parameters (a,b,L,const,phi).  The existing analytic elements keep
// their smaller ad::Jet for speed.
struct RFJet
{
  double v;
  double d[RF_DUAL_N];

  RFJet() : v(0.0) { for (int i = 0; i < RF_DUAL_N; ++i) d[i] = 0.0; }
  RFJet(double x) : v(x) { for (int i = 0; i < RF_DUAL_N; ++i) d[i] = 0.0; }
  RFJet(int x) : v((double)x) { for (int i = 0; i < RF_DUAL_N; ++i) d[i] = 0.0; }
};

inline RFJet operator+(const RFJet &a, const RFJet &b)
{
  RFJet r(a);
  r.v += b.v;
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] += b.d[i];
  return r;
}

inline RFJet operator-(const RFJet &a, const RFJet &b)
{
  RFJet r(a);
  r.v -= b.v;
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] -= b.d[i];
  return r;
}

inline RFJet operator-(const RFJet &a)
{
  RFJet r(a);
  r.v = -r.v;
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = -r.d[i];
  return r;
}

inline RFJet operator*(const RFJet &a, const RFJet &b)
{
  RFJet r;
  r.v = a.v * b.v;
  for (int i = 0; i < RF_DUAL_N; ++i)
    r.d[i] = a.d[i] * b.v + a.v * b.d[i];
  return r;
}

inline RFJet operator/(const RFJet &a, const RFJet &b)
{
  RFJet r;
  const double inv = 1.0 / b.v;
  r.v = a.v * inv;
  for (int i = 0; i < RF_DUAL_N; ++i)
    r.d[i] = (a.d[i] * b.v - a.v * b.d[i]) * inv * inv;
  return r;
}

inline RFJet &operator+=(RFJet &a, const RFJet &b)
{
  a.v += b.v;
  for (int i = 0; i < RF_DUAL_N; ++i) a.d[i] += b.d[i];
  return a;
}

inline RFJet &operator-=(RFJet &a, const RFJet &b)
{
  a.v -= b.v;
  for (int i = 0; i < RF_DUAL_N; ++i) a.d[i] -= b.d[i];
  return a;
}

inline RFJet &operator*=(RFJet &a, const RFJet &b)
{
  for (int i = 0; i < RF_DUAL_N; ++i)
    a.d[i] = a.d[i] * b.v + a.v * b.d[i];
  a.v *= b.v;
  return a;
}

inline RFJet &operator/=(RFJet &a, const RFJet &b)
{
  const double inv = 1.0 / b.v;
  for (int i = 0; i < RF_DUAL_N; ++i)
    a.d[i] = (a.d[i] * b.v - a.v * b.d[i]) * inv * inv;
  a.v *= inv;
  return a;
}

inline RFJet rf_sqrt(const RFJet &a)
{
  RFJet r;
  r.v = std::sqrt(a.v);
  if (r.v == 0.0)
  {
    for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = 0.0;
    return r;
  }
  const double fac = 0.5 / r.v;
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = a.d[i] * fac;
  return r;
}

inline RFJet rf_exp(const RFJet &a)
{
  RFJet r;
  r.v = std::exp(a.v);
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = r.v * a.d[i];
  return r;
}

inline RFJet rf_sin(const RFJet &a)
{
  RFJet r;
  r.v = std::sin(a.v);
  const double c = std::cos(a.v);
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = c * a.d[i];
  return r;
}

inline RFJet rf_cos(const RFJet &a)
{
  RFJet r;
  r.v = std::cos(a.v);
  const double s = -std::sin(a.v);
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = s * a.d[i];
  return r;
}

inline RFJet rf_bessj0(const RFJet &a)
{
  RFJet r;
  r.v = ::bessj0(a.v);
  const double j1 = ::bessj1(a.v);
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = -j1 * a.d[i];
  return r;
}

inline RFJet rf_bessj1(const RFJet &a)
{
  RFJet r;
  r.v = ::bessj1(a.v);
  const double j0 = ::bessj0(a.v);
  const double deriv = (std::fabs(a.v) < 1e-12)
                       ? 0.5 : (j0 - r.v / a.v);
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = deriv * a.d[i];
  return r;
}

inline RFJet rf_bessi0(const RFJet &a)
{
  RFJet r;
  r.v = ::bessi0(a.v);
  const double i1 = ::bessi1(a.v);
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = i1 * a.d[i];
  return r;
}

inline RFJet rf_bessi1(const RFJet &a)
{
  RFJet r;
  r.v = ::bessi1(a.v);
  const double i0 = ::bessi0(a.v);
  const double deriv = (std::fabs(a.v) < 1e-12)
                       ? 0.5 : (i0 - r.v / a.v);
  for (int i = 0; i < RF_DUAL_N; ++i) r.d[i] = deriv * a.d[i];
  return r;
}

// J1(k r)/r and I1(k r)/r as smooth functions of r, including r=0.
inline RFJet rf_j1_over_r(const RFJet &k, const RFJet &r)
{
  if (std::fabs(r.v) < 1e-13) return k / 2.0;
  return rf_bessj1(k * r) / r;
}

inline RFJet rf_i1_over_r(const RFJet &k, const RFJet &r)
{
  if (std::fabs(r.v) < 1e-13) return k / 2.0;
  return rf_bessi1(k * r) / r;
}

template <size_t N>
std::array<RFJet, N> rf_gauss_derivatives(const RFJet &x, const RFJet &sigma)
{
  RFJet scale = 1.0 / (rf_sqrt(RFJet(2.0)) * sigma);
  std::array<RFJet, N> result;
  result[0] = RFJet(1.0);
  result[1] = 2.0 * x * scale;
  for (size_t i = 2; i < N; ++i)
    result[i] = -2.0 * double(i - 1) * result[i - 2]
                + 2.0 * x * scale * result[i - 1];
  RFJet acc(1.0);
  for (size_t i = 1; i < N; ++i)
  {
    acc *= -scale;
    result[i] *= acc;
  }
  RFJet gauss = rf_exp(-x * x / (2.0 * sigma * sigma));
  for (size_t i = 0; i < N; ++i) result[i] *= gauss;
  return result;
}

static inline RFJet rf_var(double v, int dir)
{
  RFJet x(v);
  x.d[dir] = 1.0;
  return x;
}

static inline RFJet rf_param(double v, int slot)
{
  RFJet x(v);
  x.d[3 + slot] = 1.0;
  return x;
}

static void rf_zero(double E[3], double B[3],
                    double dEdr[3][3], double dBdr[3][3],
                    double dEdp[AD_MAX_LOCAL_PARAMS][3],
                    double dBdp[AD_MAX_LOCAL_PARAMS][3])
{
  for (int i = 0; i < 3; ++i)
  {
    E[i] = B[i] = 0.0;
    for (int j = 0; j < 3; ++j) dEdr[i][j] = dBdr[i][j] = 0.0;
  }
  for (int j = 0; j < AD_MAX_LOCAL_PARAMS; ++j)
    for (int i = 0; i < 3; ++i) dEdp[j][i] = dBdp[j][i] = 0.0;
}

static void rf_pack(const RFJet E[3], const RFJet B[3], int nlocal,
                    double Eo[3], double Bo[3],
                    double dEdr[3][3], double dBdr[3][3],
                    double dEdp[AD_MAX_LOCAL_PARAMS][3],
                    double dBdp[AD_MAX_LOCAL_PARAMS][3])
{
  for (int c = 0; c < 3; ++c)
  {
    Eo[c] = E[c].v;
    Bo[c] = B[c].v;
    for (int d = 0; d < 3; ++d)
    {
      dEdr[c][d] = E[c].d[d];
      dBdr[c][d] = B[c].d[d];
    }
    for (int j = 0; j < AD_MAX_LOCAL_PARAMS; ++j)
    {
      dEdp[j][c] = (j < nlocal) ? E[c].d[3 + j] : 0.0;
      dBdp[j][c] = (j < nlocal) ? B[c].d[3 + j] : 0.0;
    }
  }
}

struct RfBase : public ADProvider
{
  // Local coordinates are passed in the same order GPT uses in an EBelement.
  virtual bool eval_rf(double x, double y, double z, double t,
                       RFJet E[3], RFJet B[3]) const = 0;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    RFJet Ev[3], Bv[3];
    if (!eval_rf(x, y, z, t, Ev, Bv))
    {
      rf_zero(E, B, dEdr, dBdr, dEdp, dBdp);
      return false;
    }
    rf_pack(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

template <class Info>
static int ad_rf_sim(gptpar *par, double t, Info *info)
{
  const int ipar = ad_particle_index(par);
  double E[3], B[3];
  double dEdr[3][3], dBdr[3][3];
  double dEdp[AD_MAX_LOCAL_PARAMS][3], dBdp[AD_MAX_LOCAL_PARAMS][3];
  const bool inside = info->eval_local_dual(
      par->r[0], par->r[1], par->r[2], t, E, B,
      dEdr, dBdr, dEdp, dBdp);
  if (!inside)
  {
    ad_clear_buffer(info, ipar);
    return 0;
  }
  par->E[0] = E[0]; par->E[1] = E[1]; par->E[2] = E[2];
  par->B[0] = B[0]; par->B[1] = B[1]; par->B[2] = B[2];
  ad_store_local(info, ipar, true, dEdr, dBdr, dEdp, dBdp);
  return 1;
}

template <class Info>
static void ad_rf_delete(Info *info)
{
  // Keep the provider alive for the controller's TER canonicalization.
  (void)info;
}

static constexpr double RF_X01 = 2.4048255576957727686216318;
static constexpr double RF_X11 = 3.83170597020751231561;

// ---------------------------------------------------------------------------
// Cylindrical pillbox modes
// ---------------------------------------------------------------------------

struct TM010cylcavity : RfBase
{
  double L, R, A, phi;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    if (std::fabs(z) > 0.5 * L) return false;
    RFJet Rj = rf_param(R, 0), Aj = rf_param(A, 1), Pj = rf_param(phi, 2);
    RFJet r2 = X * X + Y * Y;
    RFJet r = rf_sqrt(r2);
    if (r.v > R) return false;
    RFJet w = RF_X01 * gpt_c / Rj;
    RFJet angle = w * t + Pj;
    RFJet j0 = rf_bessj0(RF_X01 * r / Rj);
    RFJet F = rf_j1_over_r(RF_X01 / Rj, r);
    E[2] = Aj * j0 * rf_sin(angle);
    RFJet co = rf_cos(angle);
    B[0] = -Aj * F * Y * co / gpt_c;
    B[1] =  Aj * F * X * co / gpt_c;
    (void)Z;
    return true;
  }
};

struct TE011cylcavity : RfBase
{
  double L, R, A, phi;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(z) > 0.5 * L) return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet Lj = rf_param(L, 0), Rj = rf_param(R, 1);
    RFJet Aj = rf_param(A, 2), Pj = rf_param(phi, 3);
    RFJet r = rf_sqrt(X * X + Y * Y);
    if (r.v > R) return false;
    RFJet kz = gpt_pi / Lj;
    RFJet kr = RF_X11 / Rj;
    RFJet w = gpt_c * rf_sqrt(kz * kz + kr * kr);
    RFJet angle = w * t + Pj;
    RFJet j0 = rf_bessj0(kr * r);
    RFJet F = rf_j1_over_r(kr, r);
    RFJet ckz = rf_cos(kz * Z);
    RFJet skz = rf_sin(kz * Z);
    RFJet ca = rf_cos(angle);
    RFJet sa = rf_sin(angle);
    B[2] = Aj * j0 * ckz * ca;
    B[0] = Aj * (kz / kr) * X * F * skz * ca;
    B[1] = Aj * (kz / kr) * Y * F * skz * ca;
    E[0] = -Aj * (w / kr) * Y * F * ckz * sa;
    E[1] =  Aj * (w / kr) * X * F * ckz * sa;
    return true;
  }
};

struct TM110cylcavity : RfBase
{
  double L, R, A, phi;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(z) > 0.5 * L) return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet Rj = rf_param(R, 0), Aj = rf_param(A, 1), Pj = rf_param(phi, 2);
    RFJet r = rf_sqrt(X * X + Y * Y);
    if (r.v > R) return false;
    RFJet k = RF_X11 / Rj;
    RFJet w = k * gpt_c;
    RFJet angle = w * t + Pj;
    RFJet sa = rf_sin(angle), ca = rf_cos(angle);
    if (RF_X11 * r.v / R < 1e-6)
    {
      RFJet xovr = X * k;
      RFJet yovr = Y * k;
      E[2] = Aj * xovr * sa / 2.0;
      B[0] = -Aj * xovr * yovr * ca / (8.0 * gpt_c);
      B[1] = Aj * (4.0 * (yovr * yovr - 8.0)
                   - xovr * xovr * (yovr * yovr - 12.0))
             * ca / (64.0 * gpt_c);
    }
    else
    {
      RFJet J1 = rf_bessj1(k * r);
      RFJet J0 = rf_bessj0(k * r);
      RFJet F = rf_j1_over_r(k, r);
      RFJet cosxy = X / r;
      RFJet sinxy = Y / r;
      E[2] = Aj * cosxy * sa * J1;
      RFJet Br = -Aj * sinxy * ca * F / w;
      RFJet Bphi = -Aj * cosxy * ca * (J0 * k - F) / w;
      B[0] = Br * cosxy - Bphi * sinxy;
      B[1] = Br * sinxy + Bphi * cosxy;
    }
    (void)Z;
    return true;
  }
};

// ---------------------------------------------------------------------------
// Gaussian-profile cylindrical modes
// ---------------------------------------------------------------------------

struct TM010gauss : RfBase
{
  double A, sigma, phi, omega;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(z) > 5.0 * sigma) return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet Aj = rf_param(A, 0), Sj = rf_param(sigma, 1);
    RFJet Pj = rf_param(phi, 2), Oj = rf_param(omega, 3);
    RFJet r2 = X * X + Y * Y;
    RFJet k = Oj / gpt_c, k2 = k * k;
    RFJet angle = Oj * t + Pj;
    const auto Ep = rf_gauss_derivatives<6>(Z, Sj);
    RFJet sa = rf_sin(angle), ca = rf_cos(angle);
    E[2] = Aj * (64.0 * Ep[0] + r2 * (-16.0 * k2 * Ep[0] - 16.0 * Ep[2]
             + r2 * (k2 * (k2 * Ep[0] + 2.0 * Ep[2]) + Ep[4]))) * ca / 64.0;
    RFJet Eror = Aj * ca * (-192.0 * Ep[1]
                 + r2 * (24.0 * k2 * Ep[1] + 24.0 * Ep[3]
                 + r2 * (k2 * (-(k2 * Ep[1]) - 2.0 * Ep[3]) - Ep[5]))) / 384.0;
    E[0] = X * Eror;
    E[1] = Y * Eror;
    RFJet Bphior = Aj * sa * (-192.0 * k * Ep[0]
                    + r2 * (k * (24.0 * k2 * Ep[0] + 24.0 * Ep[2])
                    + k * r2 * (k2 * (-(k2 * Ep[0]) - 2.0 * Ep[2]) - Ep[4])))
                    / (384.0 * gpt_c);
    B[0] = -Y * Bphior;
    B[1] =  X * Bphior;
    return true;
  }
};

struct TE011gauss : RfBase
{
  double A, sigma, phi, omega;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(z) > 5.0 * sigma) return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet Aj = rf_param(A, 0), Sj = rf_param(sigma, 1);
    RFJet Pj = rf_param(phi, 2), Oj = rf_param(omega, 3);
    RFJet r2 = X * X + Y * Y;
    RFJet k = Oj / gpt_c, k2 = k * k;
    RFJet angle = Oj * t + Pj;
    const auto Bp = rf_gauss_derivatives<6>(Z, Sj);
    RFJet sa = rf_sin(angle), ca = rf_cos(angle);
    B[2] = Aj * (64.0 * Bp[0] + r2 * (-16.0 * k2 * Bp[0] - 16.0 * Bp[2]
             + r2 * (k2 * (k2 * Bp[0] + 2.0 * Bp[2]) + Bp[4]))) * ca / 64.0;
    RFJet Bror = Aj * ca * (-192.0 * Bp[1]
                 + r2 * (24.0 * k2 * Bp[1] + 24.0 * Bp[3]
                 + r2 * (k2 * (-(k2 * Bp[1]) - 2.0 * Bp[3]) - Bp[5]))) / 384.0;
    B[0] = X * Bror;
    B[1] = Y * Bror;
    RFJet Ephior = -Aj * gpt_c * sa * (-192.0 * k * Bp[0]
                    + r2 * (k * (24.0 * k2 * Bp[0] + 24.0 * Bp[2])
                    + k * r2 * (k2 * (-(k2 * Bp[0]) - 2.0 * Bp[2]) - Bp[4])))
                    / 384.0;
    E[0] = -Y * Ephior;
    E[1] =  X * Ephior;
    return true;
  }
};

struct TE110gauss : RfBase
{
  double A, sigma, phi, omega;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(z) > 5.0 * sigma) return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet Aj = rf_param(A, 0), Sj = rf_param(sigma, 1);
    RFJet Pj = rf_param(phi, 2), Oj = rf_param(omega, 3);
    RFJet x2 = X * X, y2 = Y * Y, r2 = x2 + y2, r4 = r2 * r2;
    RFJet k = Oj / gpt_c, k2 = k * k, k4 = k2 * k2;
    RFJet angle = Oj * t + Pj;
    const auto Ep = rf_gauss_derivatives<6>(Z, Sj);
    RFJet sa = rf_sin(angle), ca = rf_cos(angle);
    E[0] = Aj * ca * ((192.0 - 24.0 * k2 * (x2 + 3.0 * y2)
             + k4 * r2 * (x2 + 5.0 * y2)) * Ep[0]
             + 6.0 * (k2 * r4 - 4.0 * (3.0 * x2 + y2)) * Ep[2]
             + r2 * (5.0 * x2 + y2) * Ep[4]) / 192.0;
    E[1] = Aj * ca * X * Y * (k2 * (12.0 - k2 * r2) * Ep[0]
             - 12.0 * Ep[2] + r2 * Ep[4]) / 48.0;
    E[2] = Aj * ca * X * ((192.0 + k2 * r2 * (-24.0 + k2 * r2)) * Ep[1]
             + r2 * (2.0 * (-12.0 + k2 * r2) * Ep[3] + r2 * Ep[5])) / 192.0;
    B[0] = -Aj * sa * k * X * Y * ((-12.0 + k2 * r2) * Ep[1]
             + r2 * Ep[3]) / (24.0 * gpt_c);
    B[1] = Aj * sa * k * (X - Y) * (X + Y) * ((-12.0 + k2 * r2) * Ep[1]
             + r2 * Ep[3]) / (48.0 * gpt_c);
    B[2] = -Aj * sa * k * Y * ((192.0 + k2 * r2 * (-24.0 + k2 * r2)) * Ep[0]
             + r2 * (2.0 * (-12.0 + k2 * r2) * Ep[2] + r2 * Ep[4]))
             / (192.0 * gpt_c);
    return true;
  }
};

struct TM110gauss : RfBase
{
  double A, sigma, phi, omega;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(z) > 5.0 * sigma) return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet Aj = rf_param(A, 0), Sj = rf_param(sigma, 1);
    RFJet Pj = rf_param(phi, 2), Oj = rf_param(omega, 3);
    RFJet x2 = X * X, y2 = Y * Y, r2 = x2 + y2, r4 = r2 * r2;
    RFJet k = Oj / gpt_c, k2 = k * k, k4 = k2 * k2;
    RFJet angle = Oj * t + Pj;
    const auto Bp = rf_gauss_derivatives<6>(Z, Sj);
    RFJet sa = rf_sin(angle), ca = rf_cos(angle);
    E[0] = Aj * ca * gpt_c * k * (X - Y) * (X + Y)
             * ((-12.0 + k2 * r2) * Bp[1] + r2 * Bp[3]) / 48.0;
    E[1] = Aj * ca * gpt_c * k * X * Y
             * ((-12.0 + k2 * r2) * Bp[1] + r2 * Bp[3]) / 24.0;
    E[2] = Aj * ca * gpt_c * k * X
             * ((192.0 + k2 * r2 * (-24.0 + k2 * r2)) * Bp[0]
             + r2 * (2.0 * (-12.0 + k2 * r2) * Bp[2] + r2 * Bp[4])) / 192.0;
    B[0] = Aj * sa * X * Y * (k2 * (12.0 - k2 * r2) * Bp[0]
             - 12.0 * Bp[2] + r2 * Bp[4]) / 48.0;
    B[1] = Aj * sa * ((192.0 - 24.0 * k2 * (3.0 * x2 + y2)
             + k4 * r2 * (5.0 * x2 + y2)) * Bp[0]
             + 6.0 * (k2 * r4 - 4.0 * (x2 + 3.0 * y2)) * Bp[2]
             + r2 * (x2 + 5.0 * y2) * Bp[4]) / 192.0;
    B[2] = Aj * sa * Y * ((192.0 + k2 * r2 * (-24.0 + k2 * r2)) * Bp[1]
             + r2 * (2.0 * (-12.0 + k2 * r2) * Bp[3] + r2 * Bp[5])) / 192.0;
    return true;
  }
};

// ---------------------------------------------------------------------------
// Rectangular cavities
// ---------------------------------------------------------------------------

struct TErectcavity : RfBase
{
  double a, b, L, fac, phi;
  int m, n, p;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(x) > 0.5 * a || std::fabs(y) > 0.5 * b
        || std::fabs(z) > 0.5 * L)
      return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet aj = rf_param(a, 0), bj = rf_param(b, 1), Lj = rf_param(L, 2);
    RFJet Cj = rf_param(fac, 3), Pj = rf_param(phi, 4);
    RFJet ah = aj / 2.0, bh = bj / 2.0, dh = Lj / 2.0;
    RFJet ax = double(m) * gpt_pi / aj;
    RFJet by = double(n) * gpt_pi / bj;
    RFJet dz = double(p) * gpt_pi / Lj;
    RFJet w = gpt_c * rf_sqrt(ax * ax + by * by + dz * dz);
    RFJet kc2 = ax * ax + by * by;
    RFJet f = Cj / kc2;
    RFJet xx = X + ah, yy = Y + bh, zz = Z + dh;
    RFJet sax = rf_sin(ax * xx), cax = rf_cos(ax * xx);
    RFJet say = rf_sin(by * yy), cay = rf_cos(by * yy);
    RFJet saz = rf_sin(dz * zz), caz = rf_cos(dz * zz);
    RFJet swt = rf_sin(w * t + Pj), cwt = rf_cos(w * t + Pj);
    B[0] = -f * dz * ax * sax * cay * caz * swt;
    B[1] = -f * dz * by * cax * say * caz * swt;
    B[2] =  Cj * cax * cay * saz * swt;
    E[0] =  w * f * by * cax * say * saz * cwt;
    E[1] = -w * f * ax * sax * cay * saz * cwt;
    return true;
  }
};

struct TMrectcavity : RfBase
{
  double a, b, L, fac, phi;
  int m, n, p;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(x) > 0.5 * a || std::fabs(y) > 0.5 * b
        || std::fabs(z) > 0.5 * L)
      return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet aj = rf_param(a, 0), bj = rf_param(b, 1), Lj = rf_param(L, 2);
    RFJet Cj = rf_param(fac, 3), Pj = rf_param(phi, 4);
    RFJet ah = aj / 2.0, bh = bj / 2.0, dh = Lj / 2.0;
    RFJet ax = double(m) * gpt_pi / aj;
    RFJet by = double(n) * gpt_pi / bj;
    RFJet dz = double(p) * gpt_pi / Lj;
    RFJet w = gpt_c * rf_sqrt(ax * ax + by * by + dz * dz);
    RFJet kc2 = ax * ax + by * by;
    RFJet f = Cj / kc2;
    RFJet xx = X + ah, yy = Y + bh, zz = Z + dh;
    RFJet sax = rf_sin(ax * xx), cax = rf_cos(ax * xx);
    RFJet say = rf_sin(by * yy), cay = rf_cos(by * yy);
    RFJet saz = rf_sin(dz * zz), caz = rf_cos(dz * zz);
    RFJet swt = rf_sin(w * t + Pj), cwt = rf_cos(w * t + Pj);
    E[0] = -f * dz * ax * cax * say * saz * swt;
    E[1] = -f * dz * by * sax * cay * saz * swt;
    E[2] =  Cj * sax * say * caz * swt;
    B[0] =  w * f * by * sax * cay * caz * cwt / (gpt_c * gpt_c);
    B[1] = -w * f * ax * cax * say * caz * cwt / (gpt_c * gpt_c);
    return true;
  }
};

// ---------------------------------------------------------------------------
// Travelling-wave cell
// ---------------------------------------------------------------------------

struct trwcell : RfBase
{
  double Ezef, phi, w, L;
  bool eval_rf(double x, double y, double z, double t,
               RFJet E[3], RFJet B[3]) const override
  {
    for (int i = 0; i < 3; ++i) { E[i] = RFJet(0.0); B[i] = RFJet(0.0); }
    if (std::fabs(z) > 0.5 * L) return false;
    RFJet X = rf_var(x, 0), Y = rf_var(y, 1), Z = rf_var(z, 2);
    RFJet Mj = rf_param(Ezef, 0), Pj = rf_param(phi, 1);
    RFJet Wj = rf_param(w, 2), Lj = rf_param(L, 3);
    RFJet kz = gpt_pi / (3.0 * Lj / 2.0);
    RFJet kt = rf_sqrt(kz * kz - (Wj / gpt_c) * (Wj / gpt_c));
    RFJet M = Mj * (3.0 * rf_sqrt(RFJet(3.0))) / (2.0 * gpt_pi);
    RFJet r = rf_sqrt(X * X + Y * Y);
    RFJet phase = Wj * t + Pj - kz * Z;
    RFJet s = rf_sin(phase), c = rf_cos(phase);
    RFJet F = rf_i1_over_r(kt, r);
    E[2] = M * s * rf_bessi0(kt * r);
    E[0] = M * c * X * F * kz / kt;
    E[1] = M * c * Y * F * kz / kt;
    B[0] = -M * c * Y * F * kz / (kt * gpt_c);
    B[1] =  M * c * X * F * kz / (kt * gpt_c);
    return true;
  }
};

// ---------------------------------------------------------------------------
// Registration helpers
// ---------------------------------------------------------------------------

static void rf_register2(gptinit *init, RfBase *info, const char *label,
                        const std::vector<std::string> &pnames, int nlocal)
{
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label, pnames, nlocal, tf);
}

static void rf_check_label_count(gptinit *init, int expected,
                                 const char *syntax)
{
  if (gptgetargnum(init) != expected)
    gpterror("Syntax: %s\n", syntax);
}

} // namespace

void adTM010cylcavity_init(gptinit *init)
{
  gptbuildECS(init);
  rf_check_label_count(init, 5, "adTM010cylcavity(ECS,L,R,A,phi,label)");
  TM010cylcavity *info = new TM010cylcavity();
  info->L = gptgetargdouble(init, 1);
  info->R = gptgetargdouble(init, 2);
  info->A = gptgetargdouble(init, 3);
  info->phi = gptgetargdouble(init, 4);
  if (info->L <= 0 || info->R <= 0)
    gpterror("adTM010cylcavity: cavity dimensions must be positive");
  info->has_magnetic = true;
  rf_register2(init, info, gptgetargstring(init, 5),
               {"R", "A", "phi"}, 3);
  gptaddEBelement(init, ad_rf_sim<TM010cylcavity>, ad_rf_delete<TM010cylcavity>,
                   GPTELEM_LOCAL, info);
}

void adTE011cylcavity_init(gptinit *init)
{
  gptbuildECS(init);
  rf_check_label_count(init, 5, "adTE011cylcavity(ECS,L,R,A,phi,label)");
  TE011cylcavity *info = new TE011cylcavity();
  info->L = gptgetargdouble(init, 1);
  info->R = gptgetargdouble(init, 2);
  info->A = gptgetargdouble(init, 3);
  info->phi = gptgetargdouble(init, 4);
  if (info->L <= 0 || info->R <= 0)
    gpterror("adTE011cylcavity: cavity dimensions must be positive");
  info->has_magnetic = true;
  rf_register2(init, info, gptgetargstring(init, 5),
               {"L", "R", "A", "phi"}, 4);
  gptaddEBelement(init, ad_rf_sim<TE011cylcavity>, ad_rf_delete<TE011cylcavity>,
                   GPTELEM_LOCAL, info);
}

void adTM110cylcavity_init(gptinit *init)
{
  gptbuildECS(init);
  rf_check_label_count(init, 5, "adTM110cylcavity(ECS,L,R,A,phi,label)");
  TM110cylcavity *info = new TM110cylcavity();
  info->L = gptgetargdouble(init, 1);
  info->R = gptgetargdouble(init, 2);
  info->A = gptgetargdouble(init, 3);
  info->phi = gptgetargdouble(init, 4);
  if (info->L <= 0 || info->R <= 0)
    gpterror("adTM110cylcavity: cavity dimensions must be positive");
  info->has_magnetic = true;
  rf_register2(init, info, gptgetargstring(init, 5),
               {"R", "A", "phi"}, 3);
  gptaddEBelement(init, ad_rf_sim<TM110cylcavity>, ad_rf_delete<TM110cylcavity>,
                   GPTELEM_LOCAL, info);
}

static void ad_rf_gauss_init(gptinit *init, RfBase *info,
                             const char *label, const char *syntax)
{
  rf_check_label_count(init, 5, syntax);
  info->has_magnetic = true;
  rf_register2(init, info, label, {"A", "sigma", "phi", "omega"}, 4);
}

void adTM010gauss_init(gptinit *init)
{
  gptbuildECS(init);
  TM010gauss *info = new TM010gauss();
  info->A = gptgetargdouble(init, 1);
  info->sigma = gptgetargdouble(init, 2);
  info->phi = gptgetargdouble(init, 3);
  info->omega = gptgetargdouble(init, 4);
  if (info->sigma <= 0)
    gpterror("adTM010gauss: sigma must be positive");
  ad_rf_gauss_init(init, info, gptgetargstring(init, 5),
                   "adTM010gauss(ECS,A,sigma,phi,omega,label)");
  gptaddEBelement(init, ad_rf_sim<TM010gauss>, ad_rf_delete<TM010gauss>,
                   GPTELEM_LOCAL, info);
}

void adTE011gauss_init(gptinit *init)
{
  gptbuildECS(init);
  TE011gauss *info = new TE011gauss();
  info->A = gptgetargdouble(init, 1);
  info->sigma = gptgetargdouble(init, 2);
  info->phi = gptgetargdouble(init, 3);
  info->omega = gptgetargdouble(init, 4);
  if (info->sigma <= 0)
    gpterror("adTE011gauss: sigma must be positive");
  ad_rf_gauss_init(init, info, gptgetargstring(init, 5),
                   "adTE011gauss(ECS,A,sigma,phi,omega,label)");
  gptaddEBelement(init, ad_rf_sim<TE011gauss>, ad_rf_delete<TE011gauss>,
                   GPTELEM_LOCAL, info);
}

void adTE110gauss_init(gptinit *init)
{
  gptbuildECS(init);
  TE110gauss *info = new TE110gauss();
  info->A = gptgetargdouble(init, 1);
  info->sigma = gptgetargdouble(init, 2);
  info->phi = gptgetargdouble(init, 3);
  info->omega = gptgetargdouble(init, 4);
  if (info->sigma <= 0)
    gpterror("adTE110gauss: sigma must be positive");
  ad_rf_gauss_init(init, info, gptgetargstring(init, 5),
                   "adTE110gauss(ECS,A,sigma,phi,omega,label)");
  gptaddEBelement(init, ad_rf_sim<TE110gauss>, ad_rf_delete<TE110gauss>,
                   GPTELEM_LOCAL, info);
}

void adTM110gauss_init(gptinit *init)
{
  gptbuildECS(init);
  TM110gauss *info = new TM110gauss();
  info->A = gptgetargdouble(init, 1);
  info->sigma = gptgetargdouble(init, 2);
  info->phi = gptgetargdouble(init, 3);
  info->omega = gptgetargdouble(init, 4);
  if (info->sigma <= 0)
    gpterror("adTM110gauss: sigma must be positive");
  ad_rf_gauss_init(init, info, gptgetargstring(init, 5),
                   "adTM110gauss(ECS,A,sigma,phi,omega,label)");
  gptaddEBelement(init, ad_rf_sim<TM110gauss>, ad_rf_delete<TM110gauss>,
                   GPTELEM_LOCAL, info);
}

static void ad_rf_rect_init(gptinit *init, RfBase *info,
                            const char *label)
{
  rf_check_label_count(init, 9,
                       "adTMrectcavity/adTErectcavity(ECS,a,b,L,m,n,p,const,phi,label)");
  info->has_magnetic = true;
  rf_register2(init, info, label,
               {"a", "b", "L", "const", "phi"}, 5);
}

void adTErectcavity_init(gptinit *init)
{
  gptbuildECS(init);
  TErectcavity *info = new TErectcavity();
  info->a = gptgetargdouble(init, 1);
  info->b = gptgetargdouble(init, 2);
  info->L = gptgetargdouble(init, 3);
  info->m = gptgetargint(init, 4);
  info->n = gptgetargint(init, 5);
  info->p = gptgetargint(init, 6);
  info->fac = gptgetargdouble(init, 7);
  info->phi = gptgetargdouble(init, 8);
  if (info->a <= 0 || info->b <= 0 || info->L <= 0)
    gpterror("adTErectcavity: cavity dimensions must be positive");
  if (info->m < 0 || info->n < 0 || info->p < 0)
    gpterror("adTErectcavity: mode numbers must be non-negative");
  if (info->p == 0 || (info->m == 0 && info->n == 0))
    gpterror("adTErectcavity: invalid mode numbers");
  ad_rf_rect_init(init, info, gptgetargstring(init, 9));
  gptaddEBelement(init, ad_rf_sim<TErectcavity>, ad_rf_delete<TErectcavity>,
                   GPTELEM_LOCAL, info);
}

void adTMrectcavity_init(gptinit *init)
{
  gptbuildECS(init);
  TMrectcavity *info = new TMrectcavity();
  info->a = gptgetargdouble(init, 1);
  info->b = gptgetargdouble(init, 2);
  info->L = gptgetargdouble(init, 3);
  info->m = gptgetargint(init, 4);
  info->n = gptgetargint(init, 5);
  info->p = gptgetargint(init, 6);
  info->fac = gptgetargdouble(init, 7);
  info->phi = gptgetargdouble(init, 8);
  if (info->a <= 0 || info->b <= 0 || info->L <= 0)
    gpterror("adTMrectcavity: cavity dimensions must be positive");
  if (info->m < 0 || info->n < 0 || info->p < 0)
    gpterror("adTMrectcavity: mode numbers must be non-negative");
  if (info->m == 0 && info->n == 0)
    gpterror("adTMrectcavity: invalid mode numbers");
  ad_rf_rect_init(init, info, gptgetargstring(init, 9));
  gptaddEBelement(init, ad_rf_sim<TMrectcavity>, ad_rf_delete<TMrectcavity>,
                   GPTELEM_LOCAL, info);
}

void adtrwcell_init(gptinit *init)
{
  gptbuildECS(init);
  rf_check_label_count(init, 5, "adtrwcell(ECS,Ezef,phi,w,L,label)");
  trwcell *info = new trwcell();
  info->Ezef = gptgetargdouble(init, 1);
  info->phi = gptgetargdouble(init, 2);
  info->w = gptgetargdouble(init, 3);
  info->L = gptgetargdouble(init, 4);
  if (info->L <= 0)
    gpterror("adtrwcell: cell length must be positive");
  double zlen = info->L / 2.0;
  double kz = gpt_pi / (3.0 * zlen);
  if (kz * kz - (info->w / gpt_c) * (info->w / gpt_c) <= 0)
    gpterror("adtrwcell: Kz^2-(omega/c)^2 must be positive");
  info->has_magnetic = true;
  rf_register2(init, info, gptgetargstring(init, 5),
               {"Ezef", "phi", "w", "L"}, 4);
  gptaddEBelement(init, ad_rf_sim<trwcell>, ad_rf_delete<trwcell>,
                   GPTELEM_LOCAL, info);
}
