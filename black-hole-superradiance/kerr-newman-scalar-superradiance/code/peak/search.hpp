#pragma once
#include "ray.hpp"
namespace ray {
struct Bounds {
  Z v;
  double er, ei;
};
Bounds shoot(Box t) {
  Ray r(t);
  auto step = [&](double &X, double Y, bool phase) {
    assert(Y >= X * .5 && Y <= X * 2 && Y != X);
    if (phase)
      r.step<true>(X, Y - X);
    else
      r.step<false>(X, Y - X);
    X = Y;
  };
  double X = min(.115 * r.S.c, .12 * r.D.c + .15 * r.b.c);
  if (X < .001)
    throw 0;
  r.start(X);
  while (X < .5)
    step(X, X * 1.17, true);
  r.switch_to_real(X);
  constexpr double meet = 12;
  while (X < meet)
    step(X, min(meet, 1.2 * X), false);
  Z z = r.z;
  I er = r.er, ei = r.ei;
  X = 112;
  r.z = Z(-10.75, .00036);
  r.er = 5.75;
  r.ei = .00036;
  while (X > meet)
    step(X,
         max(meet, X * (X > 103  ? .991
                        : X > 89 ? .974
                        : X > 64 ? .95
                        : X > 40 ? .922
                                 : .882)),
         false);
  return {z - r.z, (er + r.er).h, (ei + r.ei).h};
}
bool disk(Box t) {
  if (t.b.l < .07201 || t.b.h > .09199 || t.c.h > .00199)
    return false;
  auto x = t.x, s = rt(1 + t.d), mu = rt(sq(x) * (1 + t.d) - sq(gamma));
  I y = x * (1 - .888 * s) - (.434792777 - I(.888) * .448905) + .888 * sq(gamma) / (x * s + mu) +
        width(1.e-14);
  return mu.l > .44540001 && mu.h < .45239999 && y.mag() < .00024999;
}
struct Solver {
  long splits = 0, empty = 0, tests = 0, fails = 0, real = 0, imag = 0, atlas = 0, shrink = 0,
       remain = 0;
  int limit = 5000;
  void visit(Box t, int depth = 0) {
    if ((I(t.b.l) * 2 * t.x.l + 2 * t.x.l).l > 1) {
      empty++;
      return;
    }
    if (disk(t)) {
      atlas++;
      return;
    }
    double a = (t.x.h - t.x.l) * 1.6, b = t.b.h - t.b.l, c = (t.c.h - t.c.l) * .24,
           d = (t.d.h - t.d.l) * 2;
    double m = max({a, b, c, d});
    if (m <= .022 || depth > 8) {
      tests++;
      try {
        Bounds r = shoot(t);
        F A = r.v.a.widen(r.er), B = r.v.b.widen(r.ei);
        if (A.range().l > 0 || A.range().h < 0) {
          real++;
          return;
        }
        if (abs(A.d[3]) > 1.e-12 && (B - (B.d[3] / A.d[3]) * A).range().h < 0) {
          imag++;
          return;
        }
        if (abs(A.d[3]) > 1.e-12) {
          double p = A.d[3];
          A.d[3] = 0;
          I U = (-A.range()) * (p > 0 ? 1. : -1.) / abs(p);
          F del = var(t.d, 3);
          I k = I(del.c) + del.d[3] * U;
          k = {max(k.l, t.d.l), min(k.h, t.d.h)};
          if (k.l > k.h) {
            real++;
            return;
          }
          if (k.h - k.l < (t.d.h - t.d.l) * .8) {
            t.d = k;
            shrink++;
            if (disk(t)) {
              atlas++;
              return;
            }
            d = (k.h - k.l) * 2;
            m = max({a, b, c, d});
          }
        }
      } catch (int) {
        fails++;
      }
      if (m < .00015 || depth > 30 || tests > limit) {
        if (!remain)
          cerr << "remain " << t.x.mid() << " " << t.b.mid() << " " << t.c.mid() << " " << t.d.mid()
               << " m " << m << " tests " << tests << " fails " << fails << endl;
        remain++;
        return;
      }
    }
    splits++;
    Box v = t;
    int i = m == a ? 0 : m == b ? 1 : m == c ? 2 : 3;
    auto split = [](I &l, I &r) { l.h = r.l = l.mid(); };
    if (i == 0)
      split(t.x, v.x);
    if (i == 1)
      split(t.b, v.b);
    if (i == 2)
      split(t.c, v.c);
    if (i == 3)
      split(t.d, v.d);
    visit(t, depth + 1);
    visit(v, depth + 1);
  }
};
} // namespace ray
