#pragma once

#include <cmath>

#include "ad_gpt.h"

// Free-space pairwise electrostatic space charge (GPT's
// spacecharge3Dclassic model).  The small pair Jacobians live here so that the
// custom space-charge element and the AD controller use exactly the same
// softened-Coulomb convention.

bool ad_spacecharge_active();
int ad_spacecharge_count();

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
