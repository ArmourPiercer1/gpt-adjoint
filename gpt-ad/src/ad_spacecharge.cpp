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

bool g_sc_active = false;
int g_sc_count = 0;
std::string g_sc_label;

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
  return g_sc_active;
}

int ad_spacecharge_count()
{
  return g_sc_count;
}

void adspacecharge3Dclassic_init(gptinit *init)
{
  if (g_sc_count != 0)
    gpterror("adspacecharge3Dclassic: only one space-charge element is supported");
  if (gptgetargnum(init) != 1)
    gpterror("Syntax: %s(label)\n", gptgetname(init));
  g_sc_label = gptgetargstring(init, 1);
  g_sc_active = true;
  ++g_sc_count;
  gptverbose("adspacecharge3Dclassic: free-space pairwise electrostatic "
             "space charge '%s' (N-body adjoint mode)\n", g_sc_label.c_str());
  odeaddfprfunction(ODEFNC_USR, ad_sc_classic_fpr, nullptr);
}
