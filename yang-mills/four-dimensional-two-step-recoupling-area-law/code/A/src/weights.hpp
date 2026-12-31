#pragma once
#include "blocks.hpp"
// All arguments are integer millionths of the Wilson beta.
struct W {
  R beta, c0, c, u, rest, low, positive, error, denominator, v0, v1, plan[2][3],
      exact[2];
  V a;
  W(int x) : beta(q(x, 1000000)) {
    a = raw(beta, countR(12));
    c0 = a[0];
    c = raw(2 * beta, 1)[0] / sq(c0);
    rest = ex(beta) / c0;
    for (int i = 0; i < int(a.size()); i++) {
      a[i] = a[i] / (lab[i].d * c0);
      if (!i)
        a[i] = 1;
      rest = rest - a[i] * sq(R(lab[i].d));
    }
    rest = pos(rest);
    u = a[1];
    require(beta * u < 2, "monotonicity");
    if (x == 0) {
      for (int j = 1; j < int(a.size()); j++)
        a[j] = 0;
      rest = 0;
      u = 0;
    }
    for (int j = 1; j < int(a.size()); j++) {
      require(arb_is_nonnegative(a[j].v), "coefficient");
      if (j >= 3 && x)
        require(a[j] < u, "largest multiplier");
      R v = p4(a[j]);
      inc(v0, v);
      inc(v1, lab[j].t ? -v / 2 : v);
    }
    if (x)
      require(rest < u, "omitted coefficient");
    for (int i = 0; i < int(a.size()); i++)
      for (auto [j, m] : mul(lab[i].c, 1)) {
        if (j >= int(a.size()))
          continue;
        require(m == 1, "Pieri multiplicity");
        inc(plan[0][lab[j].t], q(lab[i].d, lab[j].d) * a[i] * power(a[j], 3));
        inc(plan[1][lab[j].t], sq(a[i] * a[j]));
      }
    for (int i = 0; i < 2; i++)
      exact[i] = lo(sq(u) * (plan[i][0] + plan[i][1] + plan[i][2]));
    // Lower Rayleigh quotient on 4 x 4. Every retained ordered domino
    // has distinct exposed edges. Its inner label is summed without truncation.
    R X, Y, eps, Z = 1 + p4(p4(rest));
    for (int i = 1; i < int(a.size()); i++)
      inc(Z, p4(p4(a[i])));
    for (int i = 1; i < countR(5); i++) {
      inc(X, sq(lab[i].d * power(a[i], 3)));
      for (int j = 1; j < countR(5); j++) {
        R f;
        for (auto [k, m] : mul(i, lab[j].c))
          inc(f, m * lab[k].d * a[k]);
        inc(Y, (lab[i].d * lab[j].d) * power(a[i] * a[j], 5) * f);
      }
    }
    for (int k = 1; k <= 3; k++) {
      R z = power(rest, 16 - k);
      for (int i = 1; i < int(a.size()); i++)
        inc(z, power(a[i], 16 - k));
      inc(eps, 2 * array{0, 16, 120, 464}[k] * z * power(c, k) *
                   power(u, k == 1 ? 4 : 6));
    }
    positive =
        lo(1 + 16 * X + 88 * sq(X) + 32 * Y + 208 * power(X, 3) + 256 * X * Y);
    error = hi(eps);
    denominator = hi(Z);
    low = through(*this);
    if (!x)
      low = 0;
  }
  // No monotonicity of the normalized partition function is presumed.
  R through(const W &right) const {
    return lo(4 * ln((positive - right.error) / right.denominator));
  }
  R theta(const W &b, const W &y) const {
    if (arb_equal(y.beta.v, b.beta.v))
      return 1;
    R d = ln(b.beta / beta), tau = ln(y.beta / beta) / d;
    R kap = pos((1 - tau) * ln(c0) + tau * ln(b.c0) - ln(y.c0));
    R g = lo(2 * d - ln(b.c0 / c0));
    g = -peak(-g, -ln(b.u / u));
    require(g > 0, "growth exponent");
    return small(1, tau + kap / g);
  }
  R amp(const W &x, int i, int twist) const {
    R A = plan[i][0], B = plan[i][1], C = plan[i][2], h = A + B + C;
    if (twist) {
      auto z = x.plan[i];
      h = sqrt(
          pos(sq(A) + sq(B) + sq(C) - z[0] * z[1] - z[1] * z[2] - z[2] * z[0]));
    }
    return hi(sq(u) * (h + 6 * rest * ex(beta)));
  }
  R vacuum(const W &x, int j) const {
    if (!j)
      return hi(1 + v0 + p4(rest));
    return hi(1 + (2 * v1 + v0) / 3 - (x.v0 - x.v1) / 3 + p4(rest));
  }
};
map<int, W> points;
const W &weight(int b) { return points.try_emplace(b, b).first->second; }
R interpolate(R a, R b, R theta) {
  if (!(a > 0 && b > 0))
    return peak(a, b);
  if (a > b)
    return hi(b);
  return hi(ex((1 - theta) * ln(a) + theta * ln(b)));
}
Table blend(const Table &a, const Table &b, R h) {
  Table t;
  for (auto &[k, z] : b)
    t[k] = (k[0] == 'K' || k[0] == 'Z') ? z : interpolate(a.at(k), z, h);
  return t;
}
R box3(const W &x, const W &y, Table &t) {
  R U;
  for (int j : {0, 1}) {
    R b[3] = {1, sqrt(t.at("B1") + sq(y.amp(x, 0, j))),
              sqrt(t.at("B2") + sq(y.amp(x, 1, j)))};
    R v = t.at("B0") + 8 * sq(b[1]) + 4 * sq(b[2]), Q, H;
    for (int i = 0; i < 3; i++)
      for (int k = i; k < 3; k++) {
        string s = to_string(i) + to_string(k);
        inc(Q, b[i] * b[k] * t.at("D" + s));
        inc(H, b[i] * b[k] * t.at("E" + s));
      }
    R a = y.vacuum(x, j);
    R S = p4(a) + 4 * sq(a) * v + 2 * sq(v) + 4 * a * Q + 4 * H + t.at("G");
    inc(U, (1 + j) * sq(S));
  }
  return hi(2 * ln(U / 3));
}
