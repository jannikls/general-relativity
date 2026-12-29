#pragma once
// Padded binary intervals from the Kerr-Newman transport.
// Kerr-Newman extension of Kerr matching
#ifdef __clang__
#pragma clang fp contract(off)
#pragma clang fp exceptions(strict)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
#include <flint/arb.h>
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cfenv>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>
#include <cfloat>
#include <limits>
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error Unsafe proof flags
#endif
namespace radial {
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && sizeof(long) >= 8);
// Separate round-to-nearest operations, no contractions. Relative and absolute padding.
static_assert(FLT_EVAL_METHOD == 0 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024);
inline double up(double x) { return x + (abs(x) * 0x1p-51 + 0x1p-1000); }
inline double dn(double x) { return x - (abs(x) * 0x1p-51 + 0x1p-1000); }
struct I {
  double l, h;
  I(double a = 0) : l(a), h(a) {}
  I(double a, double b) : l(a), h(b) {}
  double mag() const { return max(abs(l), abs(h)); }
  double mid() const { return (l + h) * 0.5; }
};
I width(double r) { return {-r, r}; }
I operator+(I x, I y) { return {dn(x.l + y.l), up(x.h + y.h)}; }
I operator-(I x, I y) { return {dn(x.l - y.h), up(x.h - y.l)}; }
I operator-(I x) { return {-x.h, -x.l}; }
I operator*(I x, I y) {
  double a = x.l * y.l, b = x.l * y.h, c = x.h * y.l, d = x.h * y.h;
  return {dn(min(min(a, b), min(c, d))), up(max(max(a, b), max(c, d)))};
}
I operator*(double x, I y) {
  return x >= 0 ? I(dn(x * y.l), up(x * y.h)) : I(dn(x * y.h), up(x * y.l));
}
I inv(I x) {
  assert(x.l > 0);
  return {dn(1 / x.h), up(1 / x.l)};
}
I operator/(I x, I y) { return x * inv(y); }
I sq(I x) { return {dn(x.l > 0 ? x.l * x.l : x.h < 0 ? x.h * x.h : 0), up(x.mag() * x.mag())}; }
I rt(I x) {
  assert(x.l > 0);
  return {dn(sqrt(x.l)), up(sqrt(x.h))};
}
} // namespace radial

namespace ray {
using namespace radial;
// Quadratic in four normalized parameters with real |t[i]|<=1 plus [-e,e].
// Pad by 2^-42 times a magnitude bound on all intermediate terms.
constexpr double eps = 0x1p-42, floor0 = 0x1p-900;
struct F {
  double c = 0, d[14]{}, e = 0;
  F(double x = 0) : c(x) {}
  double two() const {
    double s = 0;
    for (int i = 4; i < 14; i++)
      s += abs(d[i]);
    return s;
  }
  double lin() const { return abs(d[0]) + abs(d[1]) + abs(d[2]) + abs(d[3]) + two(); }
  double mag() const { return abs(c) + lin() + e; }
  I range() const { return I(c) + width(up(up(up(lin()) + e) + eps * lin())); }
  F exact() const {
    F a = *this;
    a.e = 0;
    return a;
  }
  F widen(double err) const {
    F a = *this;
    a.e = up(e + err);
    return a;
  }
};
F var(I x, int k) {
  F a(x.mid());
  a.d[k] = (x - I(a.c)).mag();
  return a;
}
F operator+(F a, const F &b) {
  a.e = a.e + b.e + eps * (a.mag() + b.mag()) + floor0;
  a.c += b.c;
  for (int j = 0; j < 14; j++)
    a.d[j] += b.d[j];
  return a;
}
F operator-(F a) {
  a.c = -a.c;
  for (double &t : a.d)
    t = -t;
  return a;
}
F operator-(F a, const F &b) { return a + (-b); }
F operator*(const F &a, const F &b) {
  F v(a.c * b.c);
  for (int j = 0; j < 14; j++)
    v.d[j] = a.d[j] * b.c + a.c * b.d[j];
  int k = 4;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j <= i; j++)
      v.d[k++] += a.d[i] * b.d[j] + (i == j ? 0 : a.d[j] * b.d[i]);
  v.e = abs(a.c) * b.e + abs(b.c) * a.e + (a.two() + a.e) * (b.lin() + b.e) +
        a.lin() * (b.two() + b.e) + eps * (a.mag() * b.mag()) + floor0;
  return v;
}
F operator*(double a, F b) {
  b.e = abs(a) * (b.e + eps * b.mag()) + floor0;
  b.c *= a;
  for (double &t : b.d)
    t *= a;
  return b;
}
F inverse(F a) {
  double gap = a.range().l;
  if (!(gap > 0))
    throw 0;
  F y(1 / a.c);

  F v = a;
  v.c = 0;
  F z = (-y.c) * v;
  y = (F(y.c) * (1 + z + z * z)).exact();
  // exact residual
  y.e = up((F(1) - a * y).range().mag() / gap);
  return y;
}
F operator/(F a, F b) { return a * inverse(b); }
F sqr(F a) { return a * a; }
F sqrtf(F a) {
  auto x = rt(a.range());
  F y(sqrt(a.c));

  F v = a;
  v.c = 0;
  v = (1 / a.c) * v;
  y = (y.c * (1 + .5 * v - .125 * (v * v))).exact();
  y.e = ((a - y * y).range() / (x + y.range())).mag();
  return y;
}
// Upper and lower exponential bounds by twelve squarings.
I expi(I x) {
  if (x.mag() > 25)
    throw 0;
  x = x / 4096;
  I y = 1 + x * (1 + x / 2 * (1 + x / 3 * (1 + x / 4 * (1 + x / 5 * (1 + x / 6))))) + width(1.e-18);
  for (int j = 0; j < 12; j++)
    y = sq(y);
  return y;
}
F expf(F x) {
  auto b = expi(x.c);
  F y(b.mid());
  y.e = (b - y.c).mag();
  F t = x;
  t.c = 0;
  return (y * (1 + t + .5 * (t * t)))
      .widen((expi(I(x.range().h) + I(t.range().mag())) * sq(t.range()) * t.range().mag() / 6).h);
}
struct Z {
  F a, b;
  Z(F x = 0, F y = 0) : a(x), b(y) {}
  Z exact() const { return {a.exact(), b.exact()}; }
  double mag() const { return up(a.mag() + b.mag() + eps * (a.mag() + b.mag())); }
};
Z operator+(Z x, Z y) { return {x.a + y.a, x.b + y.b}; }
Z operator-(Z x, Z y) { return {x.a - y.a, x.b - y.b}; }
Z operator*(Z x, Z y) { return {x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a}; }
Z operator*(F x, Z y) { return {x * y.a, x * y.b}; }
Z operator*(double x, Z y) { return {x * y.a, x * y.b}; }
Z rot(Z x) { return {-x.b, x.a}; }
F norm(Z x) { return x.a * x.a + x.b * x.b; }
Z divz(Z x, Z y) {
  Z z = (inverse(norm(y)) * (x * Z(y.a, -y.b))).exact();
  Z d = x - z * y;
  I l = sq(y.a.range()) + sq(y.b.range());
  if (l.l <= 0)
    throw 0;
  double e = rt((sq(d.a.range()) + sq(d.b.range()) + 1.e-120) / l).h;
  return {z.a.widen(e), z.b.widen(e)};
}
constexpr double glo = 1.72440400089e-7, ghi = 2.00001e-7;
const I gamma(glo, ghi);
struct Box {
  I x, b, c, d;
};
struct Data {
  F x, b, c, d, a, u, S, D, p, g, nu;
  Z lam, w;
  Data(Box r)
      : x(var(r.x, 0)), b(var(r.b, 1)), c(var(r.c, 2)), d(var(r.d, 3)), a(sqrtf(1 - b * b - c)),
        u(x * x * (1 + d)), S(a - (2 - c) * x), D(S - 2 * b * x), p(1 + b), g(gamma.mid()),
        w(x, g) {
    g.e = (gamma - I(g.c)).mag();
    w.b = g;
    u = u - g * g;
    Z e(a * a * x * x * d, -2 * a * a * x * g);
    double m = e.mag();
    if (!(m < .5))
      throw 0;
    I gap = 10 - 2 * I(m), off = I(8) / 35 / 5;
    double error = (off * sq(I(m)) / gap).h;
    lam = Z((2 + e.a / 5).widen(error), (e.b / 5).widen(error));
    nu = (F(1) / 5).widen((2 * rt(off) * m / gap).h);
  }
};
} // namespace ray
