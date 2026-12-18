#include <cmath>
#include <string>
#include <vector>

#include "ad_gpt.h"
#include "ad_spacecharge.h"

// elem.h defines X/Y/Z and EX..BZ macros that would shadow our local names.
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

int g_sc_count = 0;
std::string g_sc_label;
AdScModel g_sc_model = AdScModel::None;

void ad_sc3d_fpr(double t, const double *x, double *p, void *info)
{
  (void)t; (void)x; (void)p; (void)info;
  const int n = (int)pars.size();
  for (int i = 0; i < n; ++i)
  {
    if (!pars[i].alive) continue;
    double E[3] = {0,0,0}, B[3] = {0,0,0};
    for (int j = 0; j < n; ++j)
    {
      if (j == i || !pars[j].alive) continue;
      const double Q = pars[j].n * pars[j].q;
      if (Q == 0.0) continue;
      if (!(pars[j].r2 > 0.0))
        gpterror("adspacecharge3D: particle Plummer radius must be positive");
      const double d[3] = {
        pars[i].Wr[0] - pars[j].Wr[0],
        pars[i].Wr[1] - pars[j].Wr[1],
        pars[i].Wr[2] - pars[j].Wr[2]
      };
      const double src_p[3] = {
        pars[j].GBr[0], pars[j].GBr[1], pars[j].GBr[2]
      };
      double Ep[3], Bp[3];
      ad_sc3d_pair_field(d, src_p, pars[j].G, Q, pars[j].r2, Ep, Bp);
      for (int k = 0; k < 3; ++k) { E[k] += Ep[k]; B[k] += Bp[k]; }
    }
    for (int k = 0; k < 3; ++k)
    {
      pars[i].WE[k] += E[k];
      pars[i].WB[k] += B[k];
    }
  }
}

void ad_sc_classic_fpr(double t, const double *x, double *p, void *info)
{
  (void)t;
  (void)x;
  (void)p;
  (void)info;

  const int n = (int)pars.size();
  if (n <= 0) return;

  // The stock GPT element builds a compact source list first.  Doing the same
  // here keeps the inner loop identical and lets OpenMP parallelize over
  // target particles.
  std::vector<double> sx(n), sy(n), sz(n), sq(n), sr2(n);
  int ns = 0;
  for (int j = 0; j < n; ++j)
  {
    if (!pars[j].alive) continue;
    const double Q = pars[j].n * pars[j].q;
    if (Q == 0.0) continue;
    if (!(pars[j].r2 > 0.0))
      gpterror("adspacecharge3Dclassic: particle Plummer radius must be positive");
    sx[ns] = pars[j].Wr[0];
    sy[ns] = pars[j].Wr[1];
    sz[ns] = pars[j].Wr[2];
    sq[ns] = Q;
    sr2[ns] = pars[j].r2;
    ++ns;
  }
  if (ns == 0) return;

  const double ffac = ad_sc_ffac();
#pragma omp parallel for schedule(static) num_threads(gptCPUs)
  for (int i = 0; i < n; ++i)
  {
    if (!pars[i].alive) continue;
    const double Xi = pars[i].Wr[0];
    const double Yi = pars[i].Wr[1];
    const double Zi = pars[i].Wr[2];
    double Ex = 0.0, Ey = 0.0, Ez = 0.0;
    for (int j = 0; j < ns; ++j)
    {
      const double dx = Xi - sx[j];
      const double dy = Yi - sy[j];
      const double dz = Zi - sz[j];
      const double r2 = dx * dx + dy * dy + dz * dz + sr2[j];
      const double r3 = r2 * std::sqrt(r2);
      const double fac = sq[j] / r3;
      Ex += fac * dx;
      Ey += fac * dy;
      Ez += fac * dz;
    }
    pars[i].WE[0] += ffac * Ex;
    pars[i].WE[1] += ffac * Ey;
    pars[i].WE[2] += ffac * Ez;
  }
}

} // namespace

bool ad_spacecharge_active()
{
  return g_sc_model != AdScModel::None;
}

int ad_spacecharge_count()
{
  return g_sc_count;
}

AdScModel ad_spacecharge_model()
{
  return g_sc_model;
}

void adspacecharge3Dclassic_init(gptinit *init)
{
  if (g_sc_count != 0)
    gpterror("adspacecharge3Dclassic: only one space-charge element is supported");
  if (gptgetargnum(init) != 1)
    gpterror("Syntax: %s(label)\n", gptgetname(init));
  g_sc_label = gptgetargstring(init, 1);
  g_sc_model = AdScModel::Classic;
  ++g_sc_count;
  gptverbose("adspacecharge3Dclassic: free-space pairwise electrostatic "
             "space charge '%s' (N-body adjoint mode)\n", g_sc_label.c_str());
  odeaddfprfunction(ODEFNC_USR, ad_sc_classic_fpr, nullptr);
}

void adspacecharge3D_init(gptinit *init)
{
  if (g_sc_count != 0)
    gpterror("adspacecharge3D: only one space-charge element is supported");
  if (gptgetargnum(init) != 1)
    gpterror("Syntax: %s(label)\n", gptgetname(init));
  g_sc_label = gptgetargstring(init, 1);
  g_sc_model = AdScModel::Relativistic;
  ++g_sc_count;
  gptwarning("adspacecharge3D: WEAK non-symplectic space-charge gradient; "
             "the canonical gate is not a validity proof for this model. "
             "Use only as a reference gradient and disable the gate explicitly.");
  gptverbose("adspacecharge3D: relativistic pairwise space charge '%s' "
             "(WEAK non-symplectic adjoint mode)\n", g_sc_label.c_str());
  odeaddfprfunction(ODEFNC_USR, ad_sc3d_fpr, nullptr);
}
