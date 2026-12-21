#include <cmath>
#include <string>
#include <vector>

#include "ad_gpt.h"
#include "ad_runtime.h"
#include "ad_physics.h"

// elem.h defines convenience macros X/Y/Z and EX..BZ that expand to fields of
// the kernel's gptpar argument.  The template code below uses its own X/Y/Z
// names for dual numbers, so drop these macros and touch par->E/B explicitly.
#undef X
#undef Y
#undef Z
#undef BX
#undef BY
#undef BZ
#undef EX
#undef EY
#undef EZ

// ---------------------------------------------------------------------------
// Common helpers for the AD-enabled field elements.
// ---------------------------------------------------------------------------

template <class Info>
static void ad_delete_provider(Info *info)
{
  // Keep the provider alive and registered: the controller needs the field
  // models for the final canonical-momentum transformation at TER, which the
  // kernel may invoke after element exit hooks.  The process is short-lived.
  (void)info;
}

static void ad_zero_local(double E[3], double B[3],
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

template <class Info>
static int ad_sim_generic(gptpar *par, double t, Info *info)
{
  const int ipar = ad_particle_index(par);
  double E[3], B[3];
  double dEdr[3][3], dBdr[3][3];
  double dEdp[AD_MAX_LOCAL_PARAMS][3], dBdp[AD_MAX_LOCAL_PARAMS][3];
  const bool inside = info->eval_local_dual(
      par->r[0], par->r[1], par->r[2], t, E, B, dEdr, dBdr, dEdp, dBdp);
  if (!inside)
  {
    ad_clear_buffer(info, ipar);
    return 0;
  }
  par->E[0] = E[0]; par->E[1] = E[1]; par->E[2] = E[2];
  const double bs = ad_reverse_b_sign();
  par->B[0] = bs * B[0]; par->B[1] = bs * B[1]; par->B[2] = bs * B[2];
  ad_store_local(info, ipar, true, dEdr, dBdr, dEdp, dBdp);
  return 1;
}

// ---------------------------------------------------------------------------
// aderect: rectangular uniform electric field (erect with a label)
// ---------------------------------------------------------------------------

struct aderect_info : public ADProvider
{
  double a, b, L, Efield;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    if (std::fabs(x) > 0.5 * a || std::fabs(y) > 0.5 * b ||
        std::fabs(z) > 0.5 * L)
    {
      ad_zero_local(E, B, dEdr, dBdr, dEdp, dBdp);
      return false;
    }
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet A(a), Bp(b), LL(L), EE(Efield);
    A.d[3] = 1.0; Bp.d[4] = 1.0; LL.d[5] = 1.0; EE.d[6] = 1.0;
    ad::Jet Ex(0), Ey(0), Ez(0), Bx(0), By(0), Bz(0);
    Ez = EE;
    ad::Jet Ev[3] = {Ex, Ey, Ez}, Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int aderect_sim(gptpar *par, double t, aderect_info *info)
{
  return ad_sim_generic(par, t, info);
}

void aderect_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 5)
    gpterror("Syntax: %s(ECS,a,b,L,E,label)\n", gptgetname(init));
  aderect_info *info = new aderect_info();
  info->a = gptgetargdouble(init, 1);
  info->b = gptgetargdouble(init, 2);
  info->L = gptgetargdouble(init, 3);
  info->Efield = gptgetargdouble(init, 4);
  info->has_magnetic = false;
  std::string label = gptgetargstring(init, 5);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"a", "b", "L", "E"}, 4, tf);
  gptaddEBelement(init, aderect_sim, ad_delete_provider<aderect_info>,
                   GPTELEM_LOCAL, info);
}

// ---------------------------------------------------------------------------
// adquad: quadrupole with the same hard-edge/fringe model as GPT's quad
// ---------------------------------------------------------------------------

static const double AD_QUAD_CUTOFFSIGMA = 10.0;
static const double AD_QUAD_REMOVESIGMA = 1.0;

template <class T>
static void adquad_fringe(T B[3], const T &x, const T &y, const T &z)
{
  using std::sqrt;
  using std::sin;
  using std::cos;
  using std::exp;
  using std::atan2;
  const T sinx = sin(x), cosx = cos(x);
  const T siny = sin(y), cosy = cos(y);
  const T expz = exp(z);
  const T expmz = 1.0 / expz;
  const T sinhz = 0.5 * (expz - expmz);
  const T coshz = 0.5 * (expz + expmz);
  const T rcosxpluscoshz = 1.0 / (cosx + coshz);
  const T rcosypluscoshz = 1.0 / (cosy + coshz);
  B[0] = 0.25 * (-y - 2.0 * atan2(-siny, expmz + cosy) +
                  y * sinhz * rcosxpluscoshz);
  B[1] = 0.25 * (-x - 2.0 * atan2(-sinx, expmz + cosx) +
                  x * sinhz * rcosypluscoshz);
  B[2] = 0.25 * (y * sinx * rcosxpluscoshz + x * siny * rcosypluscoshz);
}

template <class T>
static void adquad_field(const T &X, const T &Y, const T &Z, double t,
                         const T &L, const T &G, const T &b1,
                         T &Bx, T &By, T &Bz)
{
  (void)t;
  const T zlen = 0.5 * L;
  if (ad_val(b1) == 0.0)
  {
    Bx = G * Y;
    By = G * X;
    Bz = T(0);
    return;
  }
  T Bn[3], Bp[3];
  adquad_fringe<T>(Bn, b1 * X, b1 * Y, b1 * (-Z - zlen));
  adquad_fringe<T>(Bp, b1 * X, b1 * Y, b1 * (Z - zlen));
  const T Gob1 = G / b1;
  Bx = -Gob1 * (Bp[0] + Bn[0]);
  By = -Gob1 * (Bp[1] + Bn[1]);
  Bz = -Gob1 * (Bp[2] - Bn[2]);
}

struct adquad_info : public ADProvider
{
  double L, G, b1;

  bool eval_A_grad_analytic(const double r[3], double t,
                            double A[3], double dAdr[3][3]) const override
  {
    (void)t;
    // The hard-edge quadrupole is a homogeneous degree-1 field in the local
    // transverse coordinates.  Its Poincare gauge can be written in closed form:
    // A = lambda^3/3 * (B x d), lambda=min(1,(L/2)/|dz|).
    // For the fringe-field model the field is smooth and the generic
    // quadrature is used instead.
    if (b1 != 0.0) return false;
    double d[3];
    ad_transform_wcs_to_local_point(this, r, d);
    const double dz = d[2];
    double lam = 1.0, dlam_dz = 0.0;
    if (std::fabs(dz) > 0.5 * L)
    {
      lam = 0.5 * L / std::fabs(dz);
      dlam_dz = -(dz >= 0.0 ? 1.0 : -1.0) * 0.5 * L / (dz * dz);
    }
    const double B[3] = {G * d[1], G * d[0], 0.0};
    double c[3];
    ad_cross(B, d, c);
    double dA[3][3];
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) dA[i][j] = 0.0;
    for (int j = 0; j < 3; ++j)
    {
      double dB[3] = {0, 0, 0};
      if (j == 0) dB[1] = G;
      else if (j == 1) dB[0] = G;
      double dbxd[3], Bj[3], e[3] = {0, 0, 0};
      e[j] = 1.0;
      ad_cross(dB, d, dbxd);
      ad_cross(B, e, Bj);
      const double dlam = (j == 2 ? dlam_dz : 0.0);
      for (int i = 0; i < 3; ++i)
        dA[i][j] = (lam * lam * lam / 3.0) * (dbxd[i] + Bj[i]) +
                   (lam * lam * dlam) * c[i];
    }
    double Aloc[3];
    for (int i = 0; i < 3; ++i) Aloc[i] = (lam * lam * lam / 3.0) * c[i];
    ad_transform_local_to_wcs(this, Aloc, A);
    ad_transform_tensor_local_to_wcs(this, dA, dAdr);
    return true;
  }

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    const double zlen = 0.5 * L;
    if (b1 == 0.0)
    {
      if (std::fabs(z) > zlen)
      {
        ad_zero_local(E, B, dEdr, dBdr, dEdp, dBdp);
        return false;
      }
    }
    else
    {
      if (std::fabs(z) > zlen + AD_QUAD_CUTOFFSIGMA / b1)
      {
        ad_zero_local(E, B, dEdr, dBdr, dEdp, dBdp);
        return false;
      }
    }
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Lp(this->L), Gp(this->G), b1p(this->b1);
    Lp.d[3] = 1.0; Gp.d[4] = 1.0; b1p.d[5] = 1.0;
    ad::Jet Bx, By, Bz;
    adquad_field<ad::Jet>(X, Y, Z, t, Lp, Gp, b1p, Bx, By, Bz);
    ad::Jet Ev[3] = {ad::Jet(0), ad::Jet(0), ad::Jet(0)};
    ad::Jet Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int adquad_sim(gptpar *par, double t, adquad_info *info)
{
  if (info->b1 != 0.0)
  {
    const double zlen = 0.5 * info->L;
    if ((par->r[0] * par->r[0] + par->r[1] * par->r[1]) *
            info->b1 * info->b1 >= gpt_pi * gpt_pi &&
        std::fabs(par->r[2]) > zlen + AD_QUAD_REMOVESIGMA / info->b1)
    {
      ad_clear_buffer(info, ad_particle_index(par));
      gptremoveparticle(par);
      return 0;
    }
  }
  return ad_sim_generic(par, t, info);
}

void adquad_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 3 && n != 4)
    gpterror("Syntax: %s(ECS,L,G,[b1],label)\n", gptgetname(init));
  adquad_info *info = new adquad_info();
  info->L = gptgetargdouble(init, 1);
  info->G = gptgetargdouble(init, 2);
  info->b1 = (n == 4 ? gptgetargdouble(init, 3) : 0.0);
  std::string label = gptgetargstring(init, n);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"L", "G", "b1"}, 3, tf);
  gptaddEBelement(init, adquad_sim, ad_delete_provider<adquad_info>,
                   GPTELEM_LOCAL, info);
}

// ---------------------------------------------------------------------------
// adsolenoid: finite-radius solenoid with GPT's Carlson-elliptic solution
// ---------------------------------------------------------------------------

template <class T>
static void adsolenoid_field(const T &X, const T &Y, const T &Z, double t,
                             const T &R, const T &I,
                             T &Bx, T &By, T &Bz)
{
  (void)t;
  using std::sqrt;
  const T ra = 1.0 / R;
  const T tx = ra * X, ty = ra * Y, tz = ra * Z;
  const T p = 2.0 * sqrt(tx * tx + ty * ty);
  const T s2 = tx * tx + ty * ty + tz * tz;
  const T rootp = 1.0 + p + s2;
  const T sqrtrootp = sqrt(rootp);
  const T rootm = 1.0 - p + s2;
  const T kp = rootm / rootp;
  const T rdv = rd_real<T>(T(0.0), kp, T(1.0), T(0.0015));
  const T rfv = rf_real<T>(T(0.0), kp, T(1.0), T(0.0025));
  const T mu0I = gpt_mu0 * I;
  const T Bt = (tz * ra / gpt_pi) *
               (rfv - 2.0 * rdv * (1.0 + s2) / (3.0 * rootp)) /
               (rootm * sqrtrootp);
  const T rxy = sqrt(tx * tx + ty * ty);
  const T ux = (ad_val(rxy) > 0.0 ? tx / rxy : T(0.0));
  const T uy = (ad_val(rxy) > 0.0 ? ty / rxy : T(0.0));
  Bx = mu0I * ux * Bt;
  By = mu0I * uy * Bt;
  Bz = mu0I * (ra / (2.0 * gpt_pi)) *
       ((2.0 - p) * rfv - 2.0 * rdv * p * (1.0 - s2) / (3.0 * rootp)) /
       (rootm * sqrtrootp);
}

struct adsolenoid_info : public ADProvider
{
  double R, I;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Rp(this->R), Ip(this->I);
    Rp.d[3] = 1.0; Ip.d[4] = 1.0;
    ad::Jet Bx, By, Bz;
    adsolenoid_field<ad::Jet>(X, Y, Z, t, Rp, Ip, Bx, By, Bz);
    ad::Jet Ev[3] = {ad::Jet(0), ad::Jet(0), ad::Jet(0)};
    ad::Jet Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int adsolenoid_sim(gptpar *par, double t, adsolenoid_info *info)
{
  return ad_sim_generic(par, t, info);
}

void adsolenoid_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 3)
    gpterror("Syntax: %s(ECS,R,I,label)\n", gptgetname(init));
  adsolenoid_info *info = new adsolenoid_info();
  info->R = gptgetargdouble(init, 1);
  info->I = gptgetargdouble(init, 2);
  std::string label = gptgetargstring(init, 3);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"R", "I"}, 2, tf);
  gptaddEBelement(init, adsolenoid_sim, ad_delete_provider<adsolenoid_info>,
                   GPTELEM_GLOBAL, info);
}

// ---------------------------------------------------------------------------
// ezgauss / bzgauss: Gaussian on-axis profile with 1..9 order off-axis terms
// ---------------------------------------------------------------------------

static const double AD_GAUSS_CUTOFFSIGMA = 10.0;

template <class T>
static void adgauss_terms(int order, const T &rw2, const T &zcw,
                          const T &zcw2, const T &Ampl, T &Brorw, T &Bz)
{
  (void)Ampl;
  switch (order)
  {
    case 1: case 2:
      Brorw = zcw / 2.0;
      Bz = T(1.0);
      break;
    case 3: case 4:
      Brorw = zcw * (0.5 + rw2 * (0.1875 - zcw2 / 16.0));
      Bz = 1.0 + rw2 * (0.25 - zcw2 / 4.0);
      break;
    case 5: case 6:
      Brorw = zcw * (0.5 + rw2 * (0.1875 - zcw2 / 16.0 +
              rw2 * (0.0390625 + (-0.026041666666666668 + zcw2 / 384.0) * zcw2)));
      Bz = 1.0 + rw2 * (0.25 - zcw2 / 4.0 +
              rw2 * (0.046875 + (-0.09375 + zcw2 / 64.0) * zcw2));
      break;
    case 7: case 8:
      Brorw = zcw * (0.5 + rw2 * (0.1875 - zcw2 / 16.0 +
              rw2 * (0.0390625 + (-0.026041666666666668 + zcw2 / 384.0) * zcw2 +
              rw2 * (0.005696614583333333 + zcw2 *
              (-0.005696614583333333 + (0.0011393229166666667 - zcw2 / 18432.0) * zcw2)))));
      Bz = 1.0 + rw2 * (0.25 - zcw2 / 4.0 +
              rw2 * (0.046875 + (-0.09375 + zcw2 / 64.0) * zcw2 +
              rw2 * (0.006510416666666667 + zcw2 *
              (-0.01953125 + (0.006510416666666667 - zcw2 / 2304.0) * zcw2))));
      break;
    case 9:
      Brorw = zcw * (0.5 + rw2 * (0.1875 - zcw2 / 16.0 +
              rw2 * (0.0390625 + (-0.026041666666666668 + zcw2 / 384.0) * zcw2 +
              rw2 * (0.005696614583333333 + zcw2 *
              (-0.005696614583333333 + (0.0011393229166666667 - zcw2 / 18432.0) * zcw2) +
              rw2 * (0.000640869140625 + zcw2 * (-0.0008544921875 + zcw2 *
              (0.00025634765625 + (-0.0000244140625 + zcw2 / 1.47456e6) * zcw2)))))));
      Bz = 1.0 + rw2 * (0.25 - zcw2 / 4.0 +
              rw2 * (0.046875 + (-0.09375 + zcw2 / 64.0) * zcw2 +
              rw2 * (0.006510416666666667 + zcw2 *
              (-0.01953125 + (0.006510416666666667 - zcw2 / 2304.0) * zcw2) +
              rw2 * (0.0007120768229166666 + zcw2 * (-0.0028483072916666665 + zcw2 *
              (0.0014241536458333333 + (-0.00018988715277777778 + zcw2 / 147456.0) * zcw2))))));
      break;
    default:
      Brorw = T(0.0);
      Bz = T(0.0);
      break;
  }
}

template <class T>
static void adezgauss_field(const T &X, const T &Y, const T &Z, double t,
                            int order, const T &amplitude, const T &width,
                            T &Ex, T &Ey, T &Ez,
                            T &Bx, T &By, T &Bz)
{
  (void)t;
  using std::sqrt;
  using std::exp;
  const T iwidth = 1.0 / width;
  const T zcw = Z * iwidth;
  const T r = sqrt(X * X + Y * Y);
  const T rw = r * iwidth;
  const T zcw2 = zcw * zcw;
  const T rw2 = rw * rw;
  const T Aexp = amplitude * exp(-0.5 * zcw2);
  T Brorw, Bzterm;
  adgauss_terms<T>(order, rw2, zcw, zcw2, amplitude, Brorw, Bzterm);
  Ex = Aexp * iwidth * X * Brorw;
  Ey = Aexp * iwidth * Y * Brorw;
  Ez = Aexp * Bzterm;
  Bx = By = Bz = T(0.0);
}

struct adezgauss_info : public ADProvider
{
  double amplitude, width;
  int order;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    if (z / width > AD_GAUSS_CUTOFFSIGMA)
    {
      ad_zero_local(E, B, dEdr, dBdr, dEdp, dBdp);
      return false;
    }
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Ap(this->amplitude), Wp(this->width);
    Ap.d[3] = 1.0; Wp.d[4] = 1.0;
    ad::Jet Ex, Ey, Ez, Bx, By, Bz;
    adezgauss_field<ad::Jet>(X, Y, Z, t, order, Ap, Wp,
                             Ex, Ey, Ez, Bx, By, Bz);
    ad::Jet Ev[3] = {Ex, Ey, Ez}, Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int adezgauss_sim(gptpar *par, double t, adezgauss_info *info)
{
  return ad_sim_generic(par, t, info);
}

void adezgauss_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 4)
    gpterror("Syntax: %s(ECS,amplitude,width,order,label)\n", gptgetname(init));
  adezgauss_info *info = new adezgauss_info();
  info->amplitude = gptgetargdouble(init, 1);
  info->width = gptgetargdouble(init, 2);
  info->order = gptgetargint(init, 3);
  if (!(info->width > 0.0))
    gpterror("%s: width must be positive\n", gptgetname(init));
  info->has_magnetic = false;
  std::string label = gptgetargstring(init, 4);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"amplitude", "width"}, 2, tf);
  gptaddEBelement(init, adezgauss_sim, ad_delete_provider<adezgauss_info>,
                   GPTELEM_GLOBAL, info);
}

template <class T>
static void adbzgauss_field(const T &X, const T &Y, const T &Z, double t,
                            int order, const T &amplitude, const T &width,
                            T &Ex, T &Ey, T &Ez,
                            T &Bx, T &By, T &Bz)
{
  (void)t;
  using std::sqrt;
  using std::exp;
  const T iwidth = 1.0 / width;
  const T zcw = Z * iwidth;
  const T r = sqrt(X * X + Y * Y);
  const T rw = r * iwidth;
  const T zcw2 = zcw * zcw;
  const T rw2 = rw * rw;
  const T Aexp = amplitude * exp(-0.5 * zcw2);
  T Brorw, Bzterm;
  adgauss_terms<T>(order, rw2, zcw, zcw2, amplitude, Brorw, Bzterm);
  Bx = Aexp * iwidth * X * Brorw;
  By = Aexp * iwidth * Y * Brorw;
  Bz = Aexp * Bzterm;
  Ex = Ey = Ez = T(0.0);
}

struct adbzgauss_info : public ADProvider
{
  double amplitude, width;
  int order;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    if (z / width > AD_GAUSS_CUTOFFSIGMA)
    {
      ad_zero_local(E, B, dEdr, dBdr, dEdp, dBdp);
      return false;
    }
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Ap(this->amplitude), Wp(this->width);
    Ap.d[3] = 1.0; Wp.d[4] = 1.0;
    ad::Jet Ex, Ey, Ez, Bx, By, Bz;
    adbzgauss_field<ad::Jet>(X, Y, Z, t, order, Ap, Wp,
                             Ex, Ey, Ez, Bx, By, Bz);
    ad::Jet Ev[3] = {Ex, Ey, Ez}, Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int adbzgauss_sim(gptpar *par, double t, adbzgauss_info *info)
{
  return ad_sim_generic(par, t, info);
}

void adbzgauss_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 4)
    gpterror("Syntax: %s(ECS,amplitude,width,order,label)\n", gptgetname(init));
  adbzgauss_info *info = new adbzgauss_info();
  info->amplitude = gptgetargdouble(init, 1);
  info->width = gptgetargdouble(init, 2);
  info->order = gptgetargint(init, 3);
  if (!(info->width > 0.0))
    gpterror("%s: width must be positive\n", gptgetname(init));
  std::string label = gptgetargstring(init, 4);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"amplitude", "width"}, 2, tf);
  gptaddEBelement(init, adbzgauss_sim, ad_delete_provider<adbzgauss_info>,
                   GPTELEM_GLOBAL, info);
}

// ---------------------------------------------------------------------------
// adbzsolenoid: finite-length solenoid on-axis Bz(z), off-axis near-axis
// ---------------------------------------------------------------------------

template <class T>
static void adbzsolenoid_field(const T &X, const T &Y, const T &Z, double t,
                               const T &R, const T &L, const T &nI,
                               T &Bx, T &By, T &Bz)
{
  (void)t;
  using std::sqrt;
  const T zlen = 0.5 * L;
  const T zpL = Z + zlen, zmL = Z - zlen;
  const T R2 = R * R;
  const T a = sqrt(zpL * zpL + R2);
  const T b = sqrt(zmL * zmL + R2);
  const T mu0nI = gpt_mu0 * nI;
  const T Br = -mu0nI * R2 * (1.0 / (a * a * a) - 1.0 / (b * b * b)) * 0.25;
  Bx = X * Br;
  By = Y * Br;
  Bz = mu0nI * (zpL / a - zmL / b) * 0.5;
}

struct adbzsolenoid_info : public ADProvider
{
  double R, L, nI;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Rp(this->R), Lp(this->L), Np(this->nI);
    Rp.d[3] = 1.0; Lp.d[4] = 1.0; Np.d[5] = 1.0;
    ad::Jet Bx, By, Bz;
    adbzsolenoid_field<ad::Jet>(X, Y, Z, t, Rp, Lp, Np, Bx, By, Bz);
    ad::Jet Ev[3] = {ad::Jet(0), ad::Jet(0), ad::Jet(0)};
    ad::Jet Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int adbzsolenoid_sim(gptpar *par, double t, adbzsolenoid_info *info)
{
  return ad_sim_generic(par, t, info);
}

void adbzsolenoid_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 4)
    gpterror("Syntax: %s(ECS,R,L,nI,label)\n", gptgetname(init));
  adbzsolenoid_info *info = new adbzsolenoid_info();
  info->R = gptgetargdouble(init, 1);
  info->L = gptgetargdouble(init, 2);
  info->nI = gptgetargdouble(init, 3);
  std::string label = gptgetargstring(init, 4);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"R", "L", "nI"}, 3, tf);
  gptaddEBelement(init, adbzsolenoid_sim, ad_delete_provider<adbzsolenoid_info>,
                   GPTELEM_GLOBAL, info);
}

// ---------------------------------------------------------------------------
// adsextupole
// ---------------------------------------------------------------------------

template <class T>
static void adsextupole_field(const T &X, const T &Y, const T &Z, double t,
                              const T &L, const T &G,
                              T &Bx, T &By, T &Bz)
{
  (void)t; (void)Z; (void)L;
  Bx = 2.0 * G * X * Y;
  By = G * (X * X - Y * Y);
  Bz = T(0.0);
}

struct adsextupole_info : public ADProvider
{
  double L, G;

  bool eval_A_grad_analytic(const double r[3], double t,
                            double A[3], double dAdr[3][3]) const override
  {
    (void)t;
    double d[3];
    ad_transform_wcs_to_local_point(this, r, d);
    const double dz = d[2];
    double lam = 1.0, dlam_dz = 0.0;
    if (std::fabs(dz) > 0.5 * L)
    {
      lam = 0.5 * L / std::fabs(dz);
      dlam_dz = -(dz >= 0.0 ? 1.0 : -1.0) * 0.5 * L / (dz * dz);
    }
    const double B[3] = {
      2.0 * G * d[0] * d[1],
      G * (d[0] * d[0] - d[1] * d[1]),
      0.0
    };
    const double dBx[3] = {2.0 * G * d[1], 2.0 * G * d[0], 0.0};
    const double dBy[3] = {2.0 * G * d[0], -2.0 * G * d[1], 0.0};
    double c[3];
    ad_cross(B, d, c);
    double dA[3][3];
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) dA[i][j] = 0.0;
    for (int j = 0; j < 3; ++j)
    {
      const double *dB = (j == 0 ? dBx : (j == 1 ? dBy : nullptr));
      double dbxd[3] = {0, 0, 0}, Bj[3], e[3] = {0, 0, 0};
      if (dB) ad_cross(dB, d, dbxd);
      e[j] = 1.0;
      ad_cross(B, e, Bj);
      const double dlam = (j == 2 ? dlam_dz : 0.0);
      for (int i = 0; i < 3; ++i)
        dA[i][j] = (lam * lam * lam * lam / 4.0) * (dbxd[i] + Bj[i]) +
                   (lam * lam * lam * dlam) * c[i];
    }
    double Aloc[3];
    for (int i = 0; i < 3; ++i) Aloc[i] = (lam * lam * lam * lam / 4.0) * c[i];
    ad_transform_local_to_wcs(this, Aloc, A);
    ad_transform_tensor_local_to_wcs(this, dA, dAdr);
    return true;
  }

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    if (std::fabs(z) > 0.5 * L)
    {
      ad_zero_local(E, B, dEdr, dBdr, dEdp, dBdp);
      return false;
    }
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Lp(this->L), Gp(this->G);
    Lp.d[3] = 1.0; Gp.d[4] = 1.0;
    ad::Jet Bx, By, Bz;
    adsextupole_field<ad::Jet>(X, Y, Z, t, Lp, Gp, Bx, By, Bz);
    ad::Jet Ev[3] = {ad::Jet(0), ad::Jet(0), ad::Jet(0)};
    ad::Jet Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int adsextupole_sim(gptpar *par, double t, adsextupole_info *info)
{
  return ad_sim_generic(par, t, info);
}

void adsextupole_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 3)
    gpterror("Syntax: %s(ECS,L,G,label)\n", gptgetname(init));
  adsextupole_info *info = new adsextupole_info();
  info->L = gptgetargdouble(init, 1);
  info->G = gptgetargdouble(init, 2);
  std::string label = gptgetargstring(init, 3);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"L", "G"}, 2, tf);
  gptaddEBelement(init, adsextupole_sim, ad_delete_provider<adsextupole_info>,
                   GPTELEM_LOCAL, info);
}

// ---------------------------------------------------------------------------
// admagdipole: magnetic point dipole
// ---------------------------------------------------------------------------

template <class T>
static void admagdipole_field(const T &X, const T &Y, const T &Z, double t,
                              const T &m, T &Bx, T &By, T &Bz)
{
  (void)t;
  using std::sqrt;
  const T r2 = X * X + Y * Y + Z * Z;
  const T r = sqrt(r2);
  const T fac = (gpt_mu0 * m) / (4.0 * gpt_pi * r * r2 * r2);
  Bx = 3.0 * fac * Z * X;
  By = 3.0 * fac * Z * Y;
  Bz = fac * (3.0 * Z * Z - r2);
}

struct admagdipole_info : public ADProvider
{
  double m;

  bool eval_A_grad_analytic(const double r[3], double t,
                            double A[3], double dAdr[3][3]) const override
  {
    (void)t;
    const double rel[3] = {r[0] - tf.o[0], r[1] - tf.o[1], r[2] - tf.o[2]};
    const double r2 = rel[0]*rel[0] + rel[1]*rel[1] + rel[2]*rel[2];
    const double rlen = std::sqrt(r2);
    for (int i = 0; i < 3; ++i)
    {
      A[i] = 0.0;
      for (int j = 0; j < 3; ++j) dAdr[i][j] = 0.0;
    }
    if (rlen <= 1e-30) return true;
    const double mvec[3] = {R[0][2] * m, R[1][2] * m, R[2][2] * m};
    double c[3];
    ad_cross(mvec, rel, c);
    const double r3 = rlen * r2;
    const double r5 = r3 * r2;
    const double fac = gpt_mu0 / (4.0 * gpt_pi);
    for (int i = 0; i < 3; ++i) A[i] = fac * c[i] / r3;
    for (int l = 0; l < 3; ++l)
    {
      double e[3] = {0, 0, 0};
      e[l] = 1.0;
      double ce[3];
      ad_cross(mvec, e, ce);
      for (int i = 0; i < 3; ++i)
        dAdr[i][l] = fac * (ce[i] / r3 - 3.0 * c[i] * rel[l] / r5);
    }
    return true;
  }

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    if (x == 0.0 && y == 0.0 && z == 0.0)
    {
      ad_zero_local(E, B, dEdr, dBdr, dEdp, dBdp);
      return false;
    }
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Mp(this->m);
    Mp.d[3] = 1.0;
    ad::Jet Bx, By, Bz;
    admagdipole_field<ad::Jet>(X, Y, Z, t, Mp, Bx, By, Bz);
    ad::Jet Ev[3] = {ad::Jet(0), ad::Jet(0), ad::Jet(0)};
    ad::Jet Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int admagdipole_sim(gptpar *par, double t, admagdipole_info *info)
{
  return ad_sim_generic(par, t, info);
}

void admagdipole_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 2)
    gpterror("Syntax: %s(ECS,m,label)\n", gptgetname(init));
  admagdipole_info *info = new admagdipole_info();
  info->m = gptgetargdouble(init, 1);
  std::string label = gptgetargstring(init, 2);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"m"}, 1, tf);
  gptaddEBelement(init, admagdipole_sim, ad_delete_provider<admagdipole_info>,
                   GPTELEM_GLOBAL, info);
}

// ---------------------------------------------------------------------------
// adbarmagnet: rectangular bar magnet (same analytical field as barmagnet)
// ---------------------------------------------------------------------------

template <class T>
static void adbarmagnet_field(const T &X, const T &Y, const T &Z, double t,
                              const T &a, const T &b, const T &L, const T &Bfield,
                              T &Bx, T &By, T &Bz)
{
  (void)t;
  using std::sqrt;
  using std::log;
  using std::atan;
  T B[3] = {T(0.0), T(0.0), T(0.0)};
  auto tBplate = [&](const T &x, const T &y, const T &z, int sign)
  {
    const T r = sqrt(x * x + y * y + z * z);
    B[0] -= sign * log(r + y);
    B[1] -= sign * log(r + x);
    B[2] += sign * atan((x * y) / (r * z));
  };
  const T ha = 0.5 * a, hb = 0.5 * b, hL = 0.5 * L;
  tBplate(X - ha, Y - hb, Z - hL, +1);
  tBplate(X - ha, Y + hb, Z - hL, -1);
  tBplate(X + ha, Y - hb, Z - hL, -1);
  tBplate(X + ha, Y + hb, Z - hL, +1);
  tBplate(X - ha, Y - hb, Z + hL, -1);
  tBplate(X - ha, Y + hb, Z + hL, +1);
  tBplate(X + ha, Y - hb, Z + hL, +1);
  tBplate(X + ha, Y + hb, Z + hL, -1);
  if (ad_val(X) < ad_val(ha) && ad_val(X) > -ad_val(ha) &&
      ad_val(Y) < ad_val(hb) && ad_val(Y) > -ad_val(hb) &&
      ad_val(Z) < ad_val(hL) && ad_val(Z) > -ad_val(hL))
    B[2] += 4.0 * gpt_pi;
  const T mfac = Bfield / (4.0 * gpt_pi);
  Bx = B[0] * mfac;
  By = B[1] * mfac;
  Bz = B[2] * mfac;
}

struct adbarmagnet_info : public ADProvider
{
  double a, b, L, Bfield;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    ad::Jet X(x), Y(y), Z(z);
    X.d[0] = 1.0; Y.d[1] = 1.0; Z.d[2] = 1.0;
    ad::Jet Ap(this->a), Bp(this->b), Lp(this->L), Bfp(this->Bfield);
    Ap.d[3] = 1.0; Bp.d[4] = 1.0; Lp.d[5] = 1.0; Bfp.d[6] = 1.0;
    ad::Jet Bx, By, Bz;
    adbarmagnet_field<ad::Jet>(X, Y, Z, t, Ap, Bp, Lp, Bfp, Bx, By, Bz);
    ad::Jet Ev[3] = {ad::Jet(0), ad::Jet(0), ad::Jet(0)};
    ad::Jet Bv[3] = {Bx, By, Bz};
    ad_pack_dual(Ev, Bv, nlocal, E, B, dEdr, dBdr, dEdp, dBdp);
    return true;
  }
};

static int adbarmagnet_sim(gptpar *par, double t, adbarmagnet_info *info)
{
  return ad_sim_generic(par, t, info);
}

void adbarmagnet_init(gptinit *init)
{
  gptbuildECS(init);
  const int n = gptgetargnum(init);
  if (n != 5)
    gpterror("Syntax: %s(ECS,a,b,L,B,label)\n", gptgetname(init));
  adbarmagnet_info *info = new adbarmagnet_info();
  info->a = gptgetargdouble(init, 1);
  info->b = gptgetargdouble(init, 2);
  info->L = gptgetargdouble(init, 3);
  info->Bfield = gptgetargdouble(init, 4);
  std::string label = gptgetargstring(init, 5);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), {"a", "b", "L", "B"}, 4, tf);
  gptaddEBelement(init, adbarmagnet_sim, ad_delete_provider<adbarmagnet_info>,
                   GPTELEM_GLOBAL, info);
}
