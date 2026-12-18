#pragma once

#include <cmath>

#include "ad_gpt.h"

// Free-space pairwise electrostatic space charge (GPT's
// spacecharge3Dclassic model).  The small pair Jacobians live here so that the
// custom space-charge element and the AD controller use exactly the same
// softened-Coulomb convention.

bool ad_spacecharge_active();
int ad_spacecharge_count();

// Weak (non-symplectic) support for GPT's relativistic pairwise
// spacecharge3D model.  The force is point-to-point and can be differentiated
// exactly; the symplectic gate will normally reject it because the
// velocity-dependent self-magnetic field is not represented by the canonical
// momentum conversion.  The controller uses this enum to select the Jacobian.
enum class AdScModel
{
  None = 0,
  Classic = 1,
  Relativistic = 2
};

AdScModel ad_spacecharge_model();

inline double ad_sc_ffac()
{
  return 1.0 / (4.0 * gpt_pi * gpt_eps0);
}

// C_i = (q_i/(m_i c)) * 1/(4 pi eps0),  Q_i = n_i q_i.
// The force on target i from source j is C_i Q_j d / (|d|^2 + r2_j)^(3/2).
inline double ad_sc_target_coeff(int i)
{
  return pars[i].q / (pars[i].m * gpt_c) * ad_sc_ffac();
}

inline double ad_sc_source_charge(int i)
{
  return pars[i].n * pars[i].q;
}

// K = d/dd [ d / (|d|^2 + eps)^(3/2) ] for d = r_target - r_source.
inline void ad_sc_pair_k(const double d[3], double eps, double K[3][3])
{
  const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2] + eps;
  if (!(r2 > 0.0))
  {
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) K[a][b] = 0.0;
    return;
  }
  const double inv = 1.0 / r2;
  const double inv3 = inv * std::sqrt(inv);
  const double inv5 = inv3 * inv;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b)
      K[a][b] = (a == b ? inv3 : 0.0) - 3.0 * d[a] * d[b] * inv5;
}

inline bool ad_sc_source_valid(int i)
{
  return pars[i].alive && ad_sc_source_charge(i) != 0.0;
}

inline bool ad_sc_target_valid(int i)
{
  return pars[i].alive;
}

inline void ad_sc3d_cross(const double a[3], const double b[3], double c[3])
{
  c[0] = a[1] * b[2] - a[2] * b[1];
  c[1] = a[2] * b[0] - a[0] * b[2];
  c[2] = a[0] * b[1] - a[1] * b[0];
}

// Field from one source in GPT's spacecharge3D pair convention.  d is
// r_target-r_source (lab frame), p is the source normalized momentum GB,
// G=sqrt(1+p^2), Q is the macro charge n*q and eps2 is the source Plummer
// radius squared.  E and B are physical fields (ffac and 1/c included).
inline void ad_sc3d_pair_field(const double d[3], const double p[3],
                               double G, double Q, double eps2,
                               double E[3], double B[3])
{
  for (int i = 0; i < 3; ++i) E[i] = B[i] = 0.0;
  if (Q == 0.0) return;
  const double alpha = 1.0 / (G + 1.0);
  double dot = d[0]*p[0] + d[1]*p[1] + d[2]*p[2];
  const double cdot = alpha * dot;
  double u[3] = {d[0] + cdot*p[0], d[1] + cdot*p[1], d[2] + cdot*p[2]};
  const double r2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2] + eps2;
  const double r = std::sqrt(r2);
  const double f = Q / (r2 * r);
  double Ep[3] = {f*u[0], f*u[1], f*u[2]};
  double tdot = Ep[0]*p[0] + Ep[1]*p[1] + Ep[2]*p[2];
  const double t = alpha * tdot;
  const double ffac = ad_sc_ffac();
  for (int i = 0; i < 3; ++i)
    E[i] = ffac * (G*Ep[i] - t*p[i]);
  double pb[3];
  ad_sc3d_cross(p, Ep, pb);
  for (int i = 0; i < 3; ++i)
    B[i] = ffac * pb[i] / gpt_c;
}

struct AdSc3dPairDerivs
{
  double E[3], B[3];
  double dEdd[3][3], dBdd[3][3];  // derivative wrt target position
  double dEdp[3][3], dBdp[3][3];  // derivative wrt source momentum
};

// Analytic first derivatives of the same pair field.  The source-position
// derivative is simply -dEdd/-dBdd because the field depends on positions
// only through d=r_target-r_source.
inline void ad_sc3d_pair_derivs(const double d[3], const double p[3],
                                double G, double Q, double eps2,
                                AdSc3dPairDerivs &out)
{
  for (int i = 0; i < 3; ++i)
  {
    out.E[i] = out.B[i] = 0.0;
    for (int j = 0; j < 3; ++j)
      out.dEdd[i][j] = out.dBdd[i][j] = 0.0;
    for (int j = 0; j < 3; ++j)
      out.dEdp[i][j] = out.dBdp[i][j] = 0.0;
  }
  if (Q == 0.0) return;
  const double alpha = 1.0 / (G + 1.0);
  const double dot = d[0]*p[0] + d[1]*p[1] + d[2]*p[2];
  const double cdot = alpha * dot;
  double u[3] = {d[0] + cdot*p[0], d[1] + cdot*p[1], d[2] + cdot*p[2]};
  const double r2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2] + eps2;
  const double r = std::sqrt(r2);
  const double f = Q / (r2 * r);
  double Ep[3] = {f*u[0], f*u[1], f*u[2]};
  const double tdot = Ep[0]*p[0] + Ep[1]*p[1] + Ep[2]*p[2];
  const double t = alpha * tdot;
  const double ffac = ad_sc_ffac();
  const double ffacB = ffac / gpt_c;
  for (int i = 0; i < 3; ++i)
  {
    out.E[i] = ffac * (G*Ep[i] - t*p[i]);
  }
  double pb[3];
  ad_sc3d_cross(p, Ep, pb);
  for (int i = 0; i < 3; ++i) out.B[i] = ffacB * pb[i];

  // A = dE'/du and M = du/dd.
  double A[3][3], M[3][3];
  const double c3 = 3.0 * f / r2;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      A[i][j] = (i == j ? f : 0.0) - c3 * u[i] * u[j];
      M[i][j] = (i == j ? 1.0 : 0.0) + alpha * p[i] * p[j];
    }

  // dE'/dd = A M.
  double dEpdd[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      double s = 0.0;
      for (int k = 0; k < 3; ++k) s += A[i][k] * M[k][j];
      dEpdd[i][j] = s;
    }
  // dE/dd = (G I - alpha p p^T) dE'/dd.
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      double s = 0.0;
      for (int k = 0; k < 3; ++k)
      {
        const double K = (i == k ? G : 0.0) - alpha * p[i] * p[k];
        s += K * dEpdd[k][j];
      }
      out.dEdd[i][j] = ffac * s;
    }

  // Source-momentum derivative.
  const double invG = 1.0 / G;
  double dalpha[3] = {
    -alpha * alpha * p[0] * invG,
    -alpha * alpha * p[1] * invG,
    -alpha * alpha * p[2] * invG
  };
  double dcdot[3] = {
    alpha * d[0] + dot * dalpha[0],
    alpha * d[1] + dot * dalpha[1],
    alpha * d[2] + dot * dalpha[2]
  };
  double dudp[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      dudp[i][j] = p[i] * dcdot[j] + (i == j ? cdot : 0.0);
  double dEpdp[3][3];  // dE'/dp
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      double s = 0.0;
      for (int k = 0; k < 3; ++k) s += A[i][k] * dudp[k][j];
      dEpdp[i][j] = s;
    }
  const double Ecdotp = Ep[0]*p[0] + Ep[1]*p[1] + Ep[2]*p[2];
  double dtdp[3];
  for (int j = 0; j < 3; ++j)
  {
    double p_dEpdp = p[0]*dEpdp[0][j] + p[1]*dEpdp[1][j] + p[2]*dEpdp[2][j];
    dtdp[j] = alpha * (p_dEpdp + Ep[j]) + Ecdotp * dalpha[j];
  }
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      double v = Ep[i] * (p[j] * invG) + G * dEpdp[i][j]
                 - p[i] * dtdp[j] - (i == j ? t : 0.0);
      out.dEdp[i][j] = ffac * v;
    }

  // B = (1/c) p x E'.  d(p x E')/dp_j = e_j x E' + p x dE'/dp_j.
  for (int j = 0; j < 3; ++j)
  {
    // Target-position derivative: p x (column j of dE'/dd).
    double col[3] = {dEpdd[0][j], dEpdd[1][j], dEpdd[2][j]};
    double cvec[3];
    ad_sc3d_cross(p, col, cvec);
    for (int i = 0; i < 3; ++i) out.dBdd[i][j] = ffacB * cvec[i];
    // Source-momentum derivative: e_j x E' + p x dE'/dp_j.
    double ej[3] = {0,0,0};
    ej[j] = 1.0;
    double t1[3], t2[3];
    ad_sc3d_cross(ej, Ep, t1);
    double colp[3] = {dEpdp[0][j], dEpdp[1][j], dEpdp[2][j]};
    ad_sc3d_cross(p, colp, t2);
    for (int i = 0; i < 3; ++i)
      out.dBdp[i][j] = ffacB * (t1[i] + t2[i]);
  }
}
