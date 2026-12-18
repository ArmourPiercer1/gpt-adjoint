#pragma once

#include <cmath>

namespace ad {

constexpr int DUAL_N = 7;   // 3 spatial directions + up to 4 local parameters

// Small fixed-size forward-mode dual number used inside the field providers.
// The value part is the physical field; d[0..2] are derivatives w.r.t. the
// local coordinates and d[3..6] w.r.t. the element's scalar parameters.
struct Jet
{
  double v;
  double d[DUAL_N];

  Jet() : v(0.0) { for (int i = 0; i < DUAL_N; ++i) d[i] = 0.0; }
  Jet(double x) : v(x) { for (int i = 0; i < DUAL_N; ++i) d[i] = 0.0; }
  Jet(int x) : v((double)x) { for (int i = 0; i < DUAL_N; ++i) d[i] = 0.0; }
};

static inline Jet make_jet(double v)
{
  return Jet(v);
}

static inline Jet& operator+=(Jet &a, const Jet &b)
{
  a.v += b.v;
  for (int i = 0; i < DUAL_N; ++i) a.d[i] += b.d[i];
  return a;
}

static inline Jet& operator-=(Jet &a, const Jet &b)
{
  a.v -= b.v;
  for (int i = 0; i < DUAL_N; ++i) a.d[i] -= b.d[i];
  return a;
}

static inline Jet& operator*=(Jet &a, const Jet &b)
{
  for (int i = 0; i < DUAL_N; ++i) a.d[i] = a.d[i] * b.v + a.v * b.d[i];
  a.v *= b.v;
  return a;
}

static inline Jet& operator/=(Jet &a, const Jet &b)
{
  const double inv = 1.0 / b.v;
  for (int i = 0; i < DUAL_N; ++i)
  {
    a.d[i] = (a.d[i] * b.v - a.v * b.d[i]) * inv * inv;
  }
  a.v *= inv;
  return a;
}

static inline Jet operator+(const Jet &a, const Jet &b)
{
  Jet r(a);
  return r += b;
}

static inline Jet operator-(const Jet &a, const Jet &b)
{
  Jet r(a);
  return r -= b;
}

static inline Jet operator-(const Jet &a)
{
  Jet r(a);
  r.v = -r.v;
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = -r.d[i];
  return r;
}

static inline Jet operator*(const Jet &a, const Jet &b)
{
  Jet r(a);
  return r *= b;
}

static inline Jet operator/(const Jet &a, const Jet &b)
{
  Jet r(a);
  return r /= b;
}

static inline bool operator<(const Jet &a, const Jet &b) { return a.v < b.v; }
static inline bool operator>(const Jet &a, const Jet &b) { return a.v > b.v; }
static inline bool operator<=(const Jet &a, const Jet &b) { return a.v <= b.v; }
static inline bool operator>=(const Jet &a, const Jet &b) { return a.v >= b.v; }
static inline bool operator==(const Jet &a, const Jet &b) { return a.v == b.v; }
static inline bool operator!=(const Jet &a, const Jet &b) { return a.v != b.v; }

static inline Jet fabs(const Jet &a)
{
  if (a.v >= 0.0) return a;
  return -a;
}

static inline Jet sqrt(const Jet &a)
{
  Jet r;
  r.v = std::sqrt(a.v);
  if (r.v == 0.0)
  {
    // A constant zero (the usual case at x=0 in the Carlson integrals) must
    // not produce 0*inf = NaN in the derivative slots.
    for (int i = 0; i < DUAL_N; ++i) r.d[i] = 0.0;
    return r;
  }
  const double fac = 0.5 / r.v;
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = a.d[i] * fac;
  return r;
}

static inline Jet exp(const Jet &a)
{
  Jet r;
  r.v = std::exp(a.v);
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = r.v * a.d[i];
  return r;
}

static inline Jet log(const Jet &a)
{
  Jet r;
  r.v = std::log(a.v);
  const double fac = 1.0 / a.v;
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = a.d[i] * fac;
  return r;
}

static inline Jet sin(const Jet &a)
{
  Jet r;
  r.v = std::sin(a.v);
  const double c = std::cos(a.v);
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = c * a.d[i];
  return r;
}

static inline Jet cos(const Jet &a)
{
  Jet r;
  r.v = std::cos(a.v);
  const double s = -std::sin(a.v);
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = s * a.d[i];
  return r;
}

static inline Jet tan(const Jet &a)
{
  Jet r;
  r.v = std::tan(a.v);
  const double c = std::cos(a.v);
  const double fac = 1.0 / (c * c);
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = fac * a.d[i];
  return r;
}

static inline Jet atan(const Jet &a)
{
  Jet r;
  r.v = std::atan(a.v);
  const double fac = 1.0 / (1.0 + a.v * a.v);
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = fac * a.d[i];
  return r;
}

static inline Jet atan2(const Jet &y, const Jet &x)
{
  Jet r;
  r.v = std::atan2(y.v, x.v);
  const double den = x.v * x.v + y.v * y.v;
  for (int i = 0; i < DUAL_N; ++i)
    r.d[i] = (x.v * y.d[i] - y.v * x.d[i]) / den;
  return r;
}

static inline Jet sinh(const Jet &a)
{
  Jet r;
  r.v = std::sinh(a.v);
  const double c = std::cosh(a.v);
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = c * a.d[i];
  return r;
}

static inline Jet cosh(const Jet &a)
{
  Jet r;
  r.v = std::cosh(a.v);
  const double s = std::sinh(a.v);
  for (int i = 0; i < DUAL_N; ++i) r.d[i] = s * a.d[i];
  return r;
}

static inline Jet pow(const Jet &a, const Jet &b)
{
  // a^b = exp(b*log(a)); handles the usual positive-a case and b=constant.
  Jet r;
  if (b.d[0] == 0.0 && b.d[1] == 0.0 && b.d[2] == 0.0 &&
      b.d[3] == 0.0 && b.d[4] == 0.0 && b.d[5] == 0.0 && b.d[6] == 0.0)
  {
    r.v = std::pow(a.v, b.v);
    const double fac = b.v * std::pow(a.v, b.v - 1.0);
    for (int i = 0; i < DUAL_N; ++i) r.d[i] = fac * a.d[i];
    return r;
  }
  r = exp(b * log(a));
  return r;
}

static inline Jet pow(const Jet &a, double b)
{
  return pow(a, Jet(b));
}

static inline Jet pow(double a, const Jet &b)
{
  return pow(Jet(a), b);
}

} // namespace ad
