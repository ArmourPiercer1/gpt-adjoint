#pragma once

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "ad_gpt.h"
#include "ad_jet.h"

// Maximum number of scalar input parameters per field element that can carry
// derivatives.  Four cover the original analytic elements; rectangular RF
// cavities expose five (a,b,L,const,phi), and the limit leaves room for one
// more without changing the provider interface.
#define AD_MAX_LOCAL_PARAMS 6

static inline double ad_val(double x) { return x; }
static inline double ad_val(const ad::Jet &x) { return x.v; }

// Field sign for the nonlinear reverse-perturbation path.  Reverse integration
// of static fields uses p -> -p, B -> -B while E is unchanged.  The providers
// still expose base (unflipped) derivatives for gradient accumulation.
inline double &ad_reverse_b_sign() { static double s = 1.0; return s; }

// A field element that exposes the automatic-derivative information needed by
// the forward/adjoint driver.  The base class handles the coordinate
// transforms and the per-particle WCS derivative buffers; each concrete
// element only supplies its local field model.
struct ADProvider
{
  std::string label;
  std::vector<std::string> pnames;
  gpttransform tf;
  double R[3][3];            // local -> WCS rotation
  double A_origin[3];        // element origin used by the Poincare gauge
  bool has_magnetic;
  int nlocal;
  std::vector<int> global_dir; // local parameter j -> global parameter index or -1

  // Per particle forward derivative buffer.  Layout:
  //   [0..8]   dE/dr (WCS, row-major component first)
  //   [9..17]  dB/dr (WCS)
  //   [18 .. ] dE/dp for local parameters, 3 components per parameter
  //   [...]    dB/dp for local parameters
  std::vector<double> buffer;

  ADProvider()
    : nlocal(0), has_magnetic(true)
  {
    A_origin[0] = A_origin[1] = A_origin[2] = 0.0;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        R[i][j] = (i == j ? 1.0 : 0.0);
  }

  virtual ~ADProvider() {}

  int stride() const { return 18 + 6 * nlocal; }

  // Evaluate the field and its local derivatives at a point in the element's
  // local coordinate system.  Returns false if the particle is outside the
  // element's field support.  Derivatives are with respect to local X/Y/Z and
  // the element's scalar parameters in the order advertised in pnames.
  virtual bool eval_local_dual(
      double x, double y, double z, double t,
      double E[3], double B[3],
      double dEdr[3][3], double dBdr[3][3],
      double dEdp[AD_MAX_LOCAL_PARAMS][3],
      double dBdp[AD_MAX_LOCAL_PARAMS][3]) const = 0;

  // Optional element-specific vector potential.  Returns true when it
  // supplied A and dA/dr; returns false to use the generic Poincare gauge
  // centred on A_origin.
  virtual bool eval_A_grad_analytic(const double r[3], double t,
                                    double A[3], double dAdr[3][3]) const
  {
    (void)r; (void)t; (void)A; (void)dAdr;
    return false;
  }
};

inline std::vector<ADProvider*>& ad_provider_list()
{
  static std::vector<ADProvider*> v;
  return v;
}

inline int ad_param_global(ADProvider *p, int j)
{
  if (!p || j < 0 || j >= (int)p->global_dir.size()) return -1;
  return p->global_dir[j];
}

inline void ad_set_provider_transform(ADProvider *p, const gpttransform &tf)
{
  p->tf = tf;
  for (int j = 0; j < 3; ++j)
  {
    double e[3] = {0.0, 0.0, 0.0};
    double o[3] = {0.0, 0.0, 0.0};
    e[j] = 1.0;
    gptdirectiontoWCS(&tf, e, o);
    for (int i = 0; i < 3; ++i) p->R[i][j] = o[i];
  }
}

inline void ad_register_provider(ADProvider *p, const char *label,
                                 const std::vector<std::string> &pnames,
                                 int nlocal, const gpttransform &tf)
{
  p->label = label ? label : "";
  p->pnames = pnames;
  p->nlocal = nlocal;
  p->global_dir.assign(nlocal, -1);
  ad_set_provider_transform(p, tf);
  p->A_origin[0] = tf.o[0];
  p->A_origin[1] = tf.o[1];
  p->A_origin[2] = tf.o[2];
  for (ADProvider *q : ad_provider_list())
  {
    if (q->label == p->label)
      gpterror("ad: duplicate element label '%s'\n", p->label.c_str());
  }
  ad_provider_list().push_back(p);
}

inline void ad_unregister_provider(ADProvider *p)
{
  std::vector<ADProvider*> &v = ad_provider_list();
  v.erase(std::remove(v.begin(), v.end(), p), v.end());
}

inline ADProvider* ad_find_provider(const std::string &label)
{
  for (ADProvider *p : ad_provider_list())
    if (p->label == label) return p;
  return nullptr;
}

inline int ad_particle_index(gptpar *par)
{
  if (!par || pars.empty()) return -1;
  const gptpar *base = pars.data();
  ptrdiff_t idx = par - base;
  if (idx < 0 || idx >= (ptrdiff_t)pars.size()) return -1;
  return (int)idx;
}

inline void ad_allocate_buffers(int npar)
{
  for (ADProvider *p : ad_provider_list())
  {
    const size_t need = (size_t)(npar > 0 ? npar : 0) * (size_t)p->stride();
    if (p->buffer.size() != need) p->buffer.assign(need, 0.0);
  }
}

inline void ad_transform_local_to_wcs(const ADProvider *p,
                                       const double in[3], double out[3])
{
  for (int i = 0; i < 3; ++i)
    out[i] = p->R[i][0] * in[0] + p->R[i][1] * in[1] + p->R[i][2] * in[2];
}

inline void ad_transform_wcs_to_local_point(const ADProvider *p,
                                             const double in[3], double out[3])
{
  const double d0 = in[0] - p->tf.o[0];
  const double d1 = in[1] - p->tf.o[1];
  const double d2 = in[2] - p->tf.o[2];
  for (int j = 0; j < 3; ++j)
    out[j] = p->R[0][j] * d0 + p->R[1][j] * d1 + p->R[2][j] * d2;
}

inline void ad_transform_tensor_local_to_wcs(const ADProvider *p,
                                              const double in[3][3],
                                              double out[3][3])
{
  double tmp[3][3];
  for (int i = 0; i < 3; ++i)
    for (int b = 0; b < 3; ++b)
    {
      tmp[i][b] = 0.0;
      for (int a = 0; a < 3; ++a) tmp[i][b] += p->R[i][a] * in[a][b];
    }
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      out[i][j] = 0.0;
      for (int b = 0; b < 3; ++b) out[i][j] += tmp[i][b] * p->R[j][b];
    }
}

inline void ad_clear_buffer(ADProvider *p, int ipar)
{
  if (ipar < 0) return;
  const int st = p->stride();
  const size_t base = (size_t)ipar * (size_t)st;
  if (base + (size_t)st <= p->buffer.size())
    std::fill(p->buffer.begin() + base, p->buffer.begin() + base + st, 0.0);
}

inline void ad_store_local(ADProvider *p, int ipar, bool inside,
                           const double dEdr[3][3], const double dBdr[3][3],
                           const double dEdp[AD_MAX_LOCAL_PARAMS][3],
                           const double dBdp[AD_MAX_LOCAL_PARAMS][3])
{
  if (ipar < 0) return;
  const int st = p->stride();
  const size_t base = (size_t)ipar * (size_t)st;
  if (base + (size_t)st > p->buffer.size())
  {
    // Normally the controller allocates all buffers at the first timestep.
    // Keep this guard for unusual particle-number changes.
    p->buffer.resize(base + (size_t)st, 0.0);
  }
  double *b = p->buffer.data() + base;
  std::fill(b, b + st, 0.0);
  if (!inside) return;

  double dEr[3][3], dBr[3][3];
  ad_transform_tensor_local_to_wcs(p, dEdr, dEr);
  ad_transform_tensor_local_to_wcs(p, dBdr, dBr);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      b[i * 3 + j] = dEr[i][j];
      b[9 + i * 3 + j] = dBr[i][j];
    }

  int off = 18;
  for (int j = 0; j < p->nlocal; ++j)
  {
    double w[3];
    ad_transform_local_to_wcs(p, dEdp[j], w);
    for (int i = 0; i < 3; ++i) b[off + 3 * j + i] = w[i];
  }
  off += 3 * p->nlocal;
  for (int j = 0; j < p->nlocal; ++j)
  {
    double w[3];
    ad_transform_local_to_wcs(p, dBdp[j], w);
    for (int i = 0; i < 3; ++i) b[off + 3 * j + i] = w[i];
  }
}

inline void ad_accumulate_spatial(const ADProvider *p, int ipar,
                                  double dEdr[3][3], double dBdr[3][3])
{
  if (ipar < 0) return;
  const int st = p->stride();
  const size_t base = (size_t)ipar * (size_t)st;
  if (base + (size_t)st > p->buffer.size()) return;
  const double *b = p->buffer.data() + base;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      dEdr[i][j] += b[i * 3 + j];
      dBdr[i][j] += b[9 + i * 3 + j];
    }
}

inline void ad_accumulate_params(const ADProvider *p, int ipar,
                                 double *dEdtheta, double *dBdtheta,
                                 int nparams)
{
  if (ipar < 0 || nparams <= 0) return;
  const int st = p->stride();
  const size_t base = (size_t)ipar * (size_t)st;
  if (base + (size_t)st > p->buffer.size()) return;
  const double *b = p->buffer.data() + base;
  const int offE = 18;
  const int offB = 18 + 3 * p->nlocal;
  for (int j = 0; j < p->nlocal; ++j)
  {
    const int g = ad_param_global(const_cast<ADProvider*>(p), j);
    if (g < 0 || g >= nparams) continue;
    for (int i = 0; i < 3; ++i)
    {
      dEdtheta[g * 3 + i] += b[offE + 3 * j + i];
      dBdtheta[g * 3 + i] += b[offB + 3 * j + i];
    }
  }
}

// Evaluate the provider at an arbitrary WCS point.  This is used by the
// adjoint pass, which walks the stored base trajectories and therefore cannot
// use the per-particle buffers filled by the kernel's own field calls.
inline bool ad_eval_wcs_full(const ADProvider *p,
                             const double rw[3], double t,
                             double Ew[3], double Bw[3],
                             double dEdr_w[3][3], double dBdr_w[3][3],
                             double dEdp_w[AD_MAX_LOCAL_PARAMS][3],
                             double dBdp_w[AD_MAX_LOCAL_PARAMS][3])
{
  double rl[3];
  ad_transform_wcs_to_local_point(p, rw, rl);
  double El[3], Bl[3];
  double dEr_l[3][3], dBr_l[3][3];
  double dEp_l[AD_MAX_LOCAL_PARAMS][3], dBp_l[AD_MAX_LOCAL_PARAMS][3];
  for (int j = 0; j < AD_MAX_LOCAL_PARAMS; ++j)
    for (int i = 0; i < 3; ++i)
    {
      dEp_l[j][i] = 0.0;
      dBp_l[j][i] = 0.0;
    }
  if (!p->eval_local_dual(rl[0], rl[1], rl[2], t, El, Bl,
                          dEr_l, dBr_l, dEp_l, dBp_l))
  {
    for (int i = 0; i < 3; ++i)
    {
      Ew[i] = Bw[i] = 0.0;
      for (int j = 0; j < 3; ++j) dEdr_w[i][j] = dBdr_w[i][j] = 0.0;
    }
    for (int j = 0; j < AD_MAX_LOCAL_PARAMS; ++j)
      for (int i = 0; i < 3; ++i) dEdp_w[j][i] = dBdp_w[j][i] = 0.0;
    return false;
  }
  ad_transform_local_to_wcs(p, El, Ew);
  ad_transform_local_to_wcs(p, Bl, Bw);
  ad_transform_tensor_local_to_wcs(p, dEr_l, dEdr_w);
  ad_transform_tensor_local_to_wcs(p, dBr_l, dBdr_w);
  for (int j = 0; j < AD_MAX_LOCAL_PARAMS; ++j)
  {
    ad_transform_local_to_wcs(p, dEp_l[j], dEdp_w[j]);
    ad_transform_local_to_wcs(p, dBp_l[j], dBdp_w[j]);
  }
  return true;
}

inline void ad_pack_dual(const ad::Jet Ev[3], const ad::Jet Bv[3],
                         int nlocal,
                         double E[3], double B[3],
                         double dEdr[3][3], double dBdr[3][3],
                         double dEdp[AD_MAX_LOCAL_PARAMS][3],
                         double dBdp[AD_MAX_LOCAL_PARAMS][3])
{
  for (int i = 0; i < 3; ++i)
  {
    E[i] = Ev[i].v;
    B[i] = Bv[i].v;
    for (int j = 0; j < 3; ++j)
    {
      dEdr[i][j] = Ev[i].d[j];
      dBdr[i][j] = Bv[i].d[j];
    }
  }
  for (int j = 0; j < AD_MAX_LOCAL_PARAMS; ++j)
    for (int i = 0; i < 3; ++i)
    {
      dEdp[j][i] = (j < nlocal ? Ev[i].d[3 + j] : 0.0);
      dBdp[j][i] = (j < nlocal ? Bv[i].d[3 + j] : 0.0);
    }
}
