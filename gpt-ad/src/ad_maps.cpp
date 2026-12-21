#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <vector>

#include "ad_gpt.h"
#include "ad_runtime.h"
#include "ad_physics.h"

// elem.h's convenience macros are for GPT's local variable names; the map
// provider uses explicit local coordinate names.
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

struct ADMapData
{
  std::vector<double> mesh[3];
  std::vector<double> f[3];
  int n[3] = {0, 0, 0};
  double ffac = 1.0;
  double off[3] = {0.0, 0.0, 0.0};
  bool isB = true;
};

static void ad_make_axis(const std::vector<double> &raw,
                         std::vector<double> &axis)
{
  axis = raw;
  std::sort(axis.begin(), axis.end());
  axis.erase(std::unique(axis.begin(), axis.end()), axis.end());
  if (axis.size() < 2)
    gpterror("ad field map: a grid axis has fewer than two distinct points");
}

static int ad_axis_index(const std::vector<double> &axis, double x)
{
  std::vector<double>::const_iterator it =
      std::lower_bound(axis.begin(), axis.end(), x);
  if (it == axis.end() || *it != x)
    gpterror("ad field map: grid coordinate %g is not on the tensor grid", x);
  return (int)(it - axis.begin());
}

// Locate one cell and interpolation fractions.  Returns false outside the map.
static bool ad_map_locate(const std::vector<double> &axis, double x,
                          int &i, double &f)
{
  const int n = (int)axis.size();
  if (x < axis.front() || x > axis.back()) return false;
  if (x == axis.back()) { i = n - 2; f = 1.0; return true; }
  if (x == axis.front()) { i = 0; f = 0.0; return true; }
  std::vector<double>::const_iterator it =
      std::upper_bound(axis.begin(), axis.end(), x);
  i = (int)(it - axis.begin()) - 1;
  if (i < 0) i = 0;
  if (i > n - 2) i = n - 2;
  f = (x - axis[i]) / (axis[i + 1] - axis[i]);
  return true;
}

// Trilinear interpolation of a canonical-order field array f[3].
// F[n] = value, dF[n][d] = dF_n/dx_d (d=0,1,2).
static bool ad_map_trilinear(const ADMapData &m,
                             double x, double y, double z,
                             double F[3], double dF[3][3])
{
  int ix, iy, iz;
  double fx, fy, fz;
  if (!ad_map_locate(m.mesh[0], x, ix, fx)) return false;
  if (!ad_map_locate(m.mesh[1], y, iy, fy)) return false;
  if (!ad_map_locate(m.mesh[2], z, iz, fz)) return false;
  const int nx = m.n[0], ny = m.n[1], nz = m.n[2];
  for (int c = 0; c < 3; ++c) {
    F[c] = 0.0;
    for (int d = 0; d < 3; ++d) dF[c][d] = 0.0;
  }
  for (int k = 0; k < 8; ++k)
  {
    const int dx = (k & 1) ? 1 : 0;
    const int dy = (k & 2) ? 1 : 0;
    const int dz = (k & 4) ? 1 : 0;
    const double wx = dx ? fx : 1.0 - fx;
    const double wy = dy ? fy : 1.0 - fy;
    const double wz = dz ? fz : 1.0 - fz;
    const double w = wx * wy * wz;
    const int idx = ((ix + dx) * ny + (iy + dy)) * nz + (iz + dz);
    for (int c = 0; c < 3; ++c)
    {
      const double v = m.f[c][idx];
      F[c] += w * v;
      dF[c][0] += ((dx ? 1.0 : -1.0) * wy * wz /
                   (m.mesh[0][ix + 1] - m.mesh[0][ix])) * v;
      dF[c][1] += (wx * (dy ? 1.0 : -1.0) * wz /
                   (m.mesh[1][iy + 1] - m.mesh[1][iy])) * v;
      dF[c][2] += (wx * wy * (dz ? 1.0 : -1.0) /
                   (m.mesh[2][iz + 1] - m.mesh[2][iz])) * v;
    }
  }
  return true;
}

static bool ad_map_bilinear(const ADMapData &m, double R, double Z,
                            double F[2], double dR[2], double dZ[2])
{
  int ir, iz;
  double fr, fz;
  if (!ad_map_locate(m.mesh[0], R, ir, fr)) return false;
  if (!ad_map_locate(m.mesh[1], Z, iz, fz)) return false;
  const int nr = m.n[0], nz = m.n[1];
  for (int c = 0; c < 2; ++c) { F[c] = dR[c] = dZ[c] = 0.0; }
  const double dr = m.mesh[0][ir + 1] - m.mesh[0][ir];
  const double dz = m.mesh[1][iz + 1] - m.mesh[1][iz];
  for (int k = 0; k < 4; ++k)
  {
    const int drc = (k & 1) ? 1 : 0;
    const int dzc = (k & 2) ? 1 : 0;
    const double wr = drc ? fr : 1.0 - fr;
    const double wz = dzc ? fz : 1.0 - fz;
    const double w = wr * wz;
    const int idx = (ir + drc) * nz + (iz + dzc);
    for (int c = 0; c < 2; ++c)
    {
      const double v = m.f[c][idx];
      F[c] += w * v;
      dR[c] += ((drc ? 1.0 : -1.0) * wz / dr) * v;
      dZ[c] += (wr * (dzc ? 1.0 : -1.0) / dz) * v;
    }
  }
  return true;
}

// Convert an axisymmetric 2D map field (F_r,F_z) and its R/Z derivatives to
// local Cartesian components and Cartesian derivatives.
static void ad_cyl_to_cart(double X, double Y, double Z,
                           const double F[2], const double dR[2],
                           const double dZ[2],
                           double out[3], double dout[3][3])
{
  (void)Z;
  const double R2 = X * X + Y * Y;
  const double R = std::sqrt(R2);
  const double Fr = F[0];
  const double Fz = F[1];
  for (int c = 0; c < 3; ++c)
    for (int d = 0; d < 3; ++d) dout[c][d] = 0.0;
  if (R > 1e-300)
  {
    const double A = Fr / R;
    const double XR = X / R;
    const double YR = Y / R;
    out[0] = A * X;
    out[1] = A * Y;
    out[2] = Fz;
    const double A_R = (dR[0] * R - Fr) / R2;
    dout[0][0] = A + X * X * A_R / R;
    dout[0][1] = X * Y * A_R / R;
    dout[0][2] = XR * dZ[0];
    dout[1][0] = X * Y * A_R / R;
    dout[1][1] = A + Y * Y * A_R / R;
    dout[1][2] = YR * dZ[0];
    dout[2][0] = XR * dR[1];
    dout[2][1] = YR * dR[1];
    dout[2][2] = dZ[1];
  }
  else
  {
    // Regular axisymmetric limit: F_r = R A, so dF_r/dR = A.
    const double A = dR[0];
    out[0] = 0.0;
    out[1] = 0.0;
    out[2] = Fz;
    dout[0][0] = A;
    dout[1][1] = A;
    dout[2][2] = dZ[1];
  }
}

template <class Info>
static void ad_map_delete(Info *info)
{
  // Keep the provider registered for the controller's TER canonicalization,
  // exactly like the analytic AD elements.
  (void)info;
}

template <class Info>
static int ad_map_sim_generic(gptpar *par, double t, Info *info)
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
  const double bs = ad_reverse_b_sign();
  par->B[0] = bs * B[0]; par->B[1] = bs * B[1]; par->B[2] = bs * B[2];
  ad_store_local(info, ipar, true, dEdr, dBdr, dEdp, dBdp);
  return 1;
}

// ---------------------------------------------------------------------------
// 3D rectangular map
// ---------------------------------------------------------------------------

struct ADMap3D : public ADProvider
{
  ADMapData m;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    (void)t;
    double F[3], dF[3][3];
    for (int p = 0; p < AD_MAX_LOCAL_PARAMS; ++p)
      for (int c = 0; c < 3; ++c) dEdp[p][c] = dBdp[p][c] = 0.0;
    if (!ad_map_trilinear(m, x - m.off[0], y - m.off[1], z - m.off[2],
                          F, dF))
    {
      for (int c = 0; c < 3; ++c)
      {
        E[c] = B[c] = 0.0;
        for (int d = 0; d < 3; ++d) dEdr[c][d] = dBdr[c][d] = 0.0;
      }
      for (int p = 0; p < AD_MAX_LOCAL_PARAMS; ++p)
        for (int c = 0; c < 3; ++c) dEdp[p][c] = dBdp[p][c] = 0.0;
      return false;
    }
    const double fac = m.ffac;
    for (int c = 0; c < 3; ++c)
    {
      const double val = fac * F[c];
      if (m.isB) { B[c] = val; E[c] = 0.0; }
      else { E[c] = val; B[c] = 0.0; }
      for (int d = 0; d < 3; ++d)
      {
        const double dv = fac * dF[c][d];
        if (m.isB) { dBdr[c][d] = dv; dEdr[c][d] = 0.0; }
        else { dEdr[c][d] = dv; dBdr[c][d] = 0.0; }
      }
      if (m.isB) dBdp[0][c] = F[c];
      else dEdp[0][c] = F[c];
      for (int d = 0; d < 3; ++d)
      {
        if (m.isB) dBdp[1 + d][c] = -fac * dF[c][d];
        else dEdp[1 + d][c] = -fac * dF[c][d];
      }
    }
    return true;
  }
};

// ---------------------------------------------------------------------------
// 2D axisymmetric map (R,Z -> radial/axial field)
// ---------------------------------------------------------------------------

struct ADMap2D : public ADProvider
{
  ADMapData m;

  bool eval_local_dual(double x, double y, double z, double t,
                       double E[3], double B[3],
                       double dEdr[3][3], double dBdr[3][3],
                       double dEdp[AD_MAX_LOCAL_PARAMS][3],
                       double dBdp[AD_MAX_LOCAL_PARAMS][3]) const override
  {
    (void)t;
    for (int p = 0; p < AD_MAX_LOCAL_PARAMS; ++p)
      for (int c = 0; c < 3; ++c) dEdp[p][c] = dBdp[p][c] = 0.0;
    const double X = x - m.off[0];
    const double Y = y - m.off[1];
    const double Z = z - m.off[2];
    const double R = std::sqrt(X * X + Y * Y);
    double F[2], dR[2], dZ[2];
    if (!ad_map_bilinear(m, R, Z, F, dR, dZ))
    {
      for (int c = 0; c < 3; ++c)
      {
        E[c] = B[c] = 0.0;
        for (int d = 0; d < 3; ++d) dEdr[c][d] = dBdr[c][d] = 0.0;
      }
      for (int p = 0; p < AD_MAX_LOCAL_PARAMS; ++p)
        for (int c = 0; c < 3; ++c) dEdp[p][c] = dBdp[p][c] = 0.0;
      return false;
    }
    double out[3], dout[3][3];
    ad_cyl_to_cart(X, Y, Z, F, dR, dZ, out, dout);
    // Cylindrical map offsets: translate the map in local X/Y/Z.  The radial
    // coordinate is invariant under a common X/Y shift only at the pattern
    // level, so convert derivatives with respect to the map-local point.
    const double fac = m.ffac;
    for (int c = 0; c < 3; ++c)
    {
      const double val = fac * out[c];
      if (m.isB) { B[c] = val; E[c] = 0.0; }
      else { E[c] = val; B[c] = 0.0; }
      for (int d = 0; d < 3; ++d)
      {
        const double dv = fac * dout[c][d];
        if (m.isB) { dBdr[c][d] = dv; dEdr[c][d] = 0.0; }
        else { dEdr[c][d] = dv; dBdr[c][d] = 0.0; }
      }
      if (m.isB) dBdp[0][c] = out[c];
      else dEdp[0][c] = out[c];
      for (int d = 0; d < 3; ++d)
      {
        if (m.isB) dBdp[1 + d][c] = -fac * dout[c][d];
        else dEdp[1 + d][c] = -fac * dout[c][d];
      }
    }
    return true;
  }
};

// ---------------------------------------------------------------------------
// GDF readers and element initialization
// ---------------------------------------------------------------------------

static void ad_read_grid_and_fields(
    gptinit *init, bool map2d, bool isB, ADMapData &m)
{
  // The caller has already consumed the ECS.  Argument layout:
  //   2D: file,r,z,fr,fz,fac,label,[dx,dy,dz]
  //   3D: file,x,y,z,fx,fy,fz,fac,label,[dx,dy,dz]
  const int n = gptgetargnum(init);
  const int expected = (map2d ? 6 : 8);
  const int label_arg = expected + 1;
  if (n != expected + 1 && n != expected + 4)
    gpterror("ad field map: wrong argument count");
  const char *filename = gptgetargstring(init, 1);
  const char *c0 = gptgetargstring(init, 2);
  const char *c1 = gptgetargstring(init, 3);
  const char *c2 = map2d ? nullptr : gptgetargstring(init, 4);
  const char *fnames[3];
  if (map2d)
  {
    fnames[0] = gptgetargstring(init, 4);
    fnames[1] = gptgetargstring(init, 5);
    fnames[2] = nullptr;
  }
  else
  {
    fnames[0] = gptgetargstring(init, 5);
    fnames[1] = gptgetargstring(init, 6);
    fnames[2] = gptgetargstring(init, 7);
  }
  m.ffac = gptgetargdouble(init, map2d ? 6 : 8);
  m.isB = isB;
  m.off[0] = m.off[1] = m.off[2] = 0.0;
  if (n == expected + 4)
  {
    m.off[0] = gptgetargdouble(init, label_arg + 1);
    m.off[1] = gptgetargdouble(init, label_arg + 2);
    m.off[2] = gptgetargdouble(init, label_arg + 3);
  }

  struct gdff ingdff;
  struct gdfmem gm;
  gdfsrinit(filename, &ingdff);
  gdfrmem(&ingdff, &gm, GDFR_ABORTONERROR);
  struct gdfdata *ds = gptinputgetgroup(&gm, filename, c0);
  int points = 0;
  double *a0 = nullptr, *a1 = nullptr, *a2 = nullptr;
  if (map2d)
  {
    a0 = gptinputdoublearray(ds, c0, &points);
    a1 = gptinputdoublearraypoints(ds, c1, points);
  }
  else
  {
    a0 = gptinputdoublearray(ds, c0, &points);
    a1 = gptinputdoublearraypoints(ds, c1, points);
    a2 = gptinputdoublearraypoints(ds, c2, points);
  }
  std::vector<double> raw[3];
  for (int i = 0; i < points; ++i)
  {
    raw[0].push_back(a0[i]);
    raw[1].push_back(a1[i]);
    if (!map2d) raw[2].push_back(a2[i]);
  }
  const int dims = map2d ? 2 : 3;
  std::set<double> sets[3];
  for (int d = 0; d < dims; ++d)
    for (double v : raw[d]) sets[d].insert(v);
  if ((int)(sets[0].size() * sets[1].size() *
            (map2d ? 1 : sets[2].size())) != points)
    gpterror("ad field map: data does not form a tensor grid");
  for (int d = 0; d < dims; ++d)
    m.mesh[d].assign(sets[d].begin(), sets[d].end());
  m.n[0] = (int)m.mesh[0].size();
  m.n[1] = (int)m.mesh[1].size();
  m.n[2] = map2d ? 1 : (int)m.mesh[2].size();
  const int nf = map2d ? 2 : 3;
  for (int c = 0; c < 3; ++c)
    m.f[c].assign((size_t)points, 0.0);
  for (int c = 0; c < nf; ++c)
  {
    double *fv = gptinputdoublearraypoints(ds, fnames[c], points);
    for (int i = 0; i < points; ++i)
    {
      const int ix = ad_axis_index(m.mesh[0], raw[0][i]);
      const int iy = ad_axis_index(m.mesh[1], raw[1][i]);
      const int iz = map2d ? 0 : ad_axis_index(m.mesh[2], raw[2][i]);
      const int idx = map2d ? ix * m.n[1] + iy
                            : (ix * m.n[1] + iy) * m.n[2] + iz;
      m.f[c][idx] = fv[i];
    }
  }
  gdfmfreechilds(&gm.ds);
}

static int ad_map3d_sim(gptpar *par, double t, ADMap3D *info)
{
  return ad_map_sim_generic(par, t, info);
}

static int ad_map2d_sim(gptpar *par, double t, ADMap2D *info)
{
  return ad_map_sim_generic(par, t, info);
}

static void ad_map3d_init_common(gptinit *init, bool isB)
{
  gptbuildECS(init);
  ADMap3D *info = new ADMap3D();
  ad_read_grid_and_fields(init, false, isB, info->m);
  info->has_magnetic = isB;
  const std::vector<std::string> pnames = {
    isB ? "Bfac" : "Efac", "dx", "dy", "dz"
  };
  std::string label = gptgetargstring(init, 9);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), pnames, 4, tf);
  gptaddEBelement(init, ad_map3d_sim, ad_map_delete<ADMap3D>,
                   GPTELEM_GLOBAL, info);
}

static void ad_map2d_init_common(gptinit *init, bool isB)
{
  gptbuildECS(init);
  ADMap2D *info = new ADMap2D();
  ad_read_grid_and_fields(init, true, isB, info->m);
  info->has_magnetic = isB;
  const std::vector<std::string> pnames = {
    isB ? "Bfac" : "Efac", "dx", "dy", "dz"
  };
  std::string label = gptgetargstring(init, 7);
  gpttransform tf;
  gptconcattransform(&tf, &init->axis->a, &init->e);
  ad_register_provider(info, label.c_str(), pnames, 4, tf);
  gptaddEBelement(init, ad_map2d_sim, ad_map_delete<ADMap2D>,
                   GPTELEM_GLOBAL, info);
}

} // namespace

void admap3D_B_init(gptinit *init) { ad_map3d_init_common(init, true); }
void admap3D_E_init(gptinit *init) { ad_map3d_init_common(init, false); }
void admap2D_B_init(gptinit *init) { ad_map2d_init_common(init, true); }
void admap2D_E_init(gptinit *init) { ad_map2d_init_common(init, false); }
