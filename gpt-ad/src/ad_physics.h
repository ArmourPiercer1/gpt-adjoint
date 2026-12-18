#pragma once

#include <cmath>

#include "ad_gpt.h"

inline void ad_cross(const double a[3], const double b[3], double c[3])
{
  c[0] = a[1] * b[2] - a[2] * b[1];
  c[1] = a[2] * b[0] - a[0] * b[2];
  c[2] = a[0] * b[1] - a[1] * b[0];
}

// Jacobian of the GPT particle equations of motion
//
//   dr/dt = c p/G,       p = GB = gamma*beta
//   dp/dt = q/(m c) [ E + (c/G) p x B ]
//
// with respect to z=(r,p).  E/B and the field derivatives are in WCS.
// J[i][j] = d F_i / d z_j.
inline void ad_force_jacobian(const double p[3], double G, double q, double m,
                              const double E[3], const double B[3],
                              const double dEdr[3][3],
                              const double dBdr[3][3],
                              double J[6][6])
{
  const double c = gpt_c;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      J[i][j] = 0.0;

  double beta[3];
  for (int i = 0; i < 3; ++i) beta[i] = p[i] / G;

  // dr/dt = c p/G  =>  d(dr/dt)/dp = c/G (I - beta beta^T)
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      J[i][3 + j] = (c / G) * ((i == j ? 1.0 : 0.0) - beta[i] * beta[j]);

  const double qmc = q / (m * c);
  const double qm = q / m;

  // d(dp/dt)/dr.  The magnetic term is c/G * (p x dB/dr_j).
  for (int j = 0; j < 3; ++j)
  {
    double db[3] = {dBdr[0][j], dBdr[1][j], dBdr[2][j]};
    double pdb[3];
    ad_cross(p, db, pdb);
    for (int i = 0; i < 3; ++i)
      J[3 + i][j] = qmc * (dEdr[i][j] + (c / G) * pdb[i]);
  }

  // d(dp/dt)/dp.  d beta/dp = (1/G)(I - beta beta^T), and
  // d(dp/dt)/dp_l = (q/m) * (d beta/dp_l) x B.
  for (int l = 0; l < 3; ++l)
  {
    double col[3] = {
      beta[0] * beta[l],
      beta[1] * beta[l],
      beta[2] * beta[l]
    };
    double dbeta[3] = {
      ((l == 0 ? 1.0 : 0.0) - col[0]) / G,
      ((l == 1 ? 1.0 : 0.0) - col[1]) / G,
      ((l == 2 ? 1.0 : 0.0) - col[2]) / G
    };
    double v[3];
    ad_cross(dbeta, B, v);
    for (int i = 0; i < 3; ++i)
      J[3 + i][3 + l] = qm * v[i];
  }
}

// Derivative of the force with respect to a scalar field parameter, holding
// the particle state fixed.
inline void ad_force_param_derivative(const double p[3], double G,
                                      double q, double m,
                                      const double dEdp[3],
                                      const double dBdp[3],
                                      double dF[6])
{
  const double c = gpt_c;
  dF[0] = dF[1] = dF[2] = 0.0;
  double pdb[3];
  ad_cross(p, dBdp, pdb);
  const double qmc = q / (m * c);
  for (int i = 0; i < 3; ++i)
    dF[3 + i] = qmc * (dEdp[i] + (c / G) * pdb[i]);
}

inline void ad_matvec6(const double J[6][6], const double v[6], double out[6])
{
  for (int i = 0; i < 6; ++i)
  {
    out[i] = 0.0;
    for (int j = 0; j < 6; ++j) out[i] += J[i][j] * v[j];
  }
}

inline void ad_matTvec6(const double J[6][6], const double v[6], double out[6])
{
  for (int j = 0; j < 6; ++j)
  {
    out[j] = 0.0;
    for (int i = 0; i < 6; ++i) out[j] += J[i][j] * v[i];
  }
}
