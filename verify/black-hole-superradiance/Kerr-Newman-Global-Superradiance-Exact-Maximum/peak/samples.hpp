#pragma once
#include "disks.hpp"
namespace atlas {
constexpr int nx = 42, ny = 32, nz = 11, nn = nx * ny * nz;
constexpr int lengths[] = {nx, ny, nz};
R cosine(int i, int j, int n) {
  R r = R((2 * i + 1) * j) / (2 * n);
  arb_cos_pi(r.v, r.v, precision);
  return r;
}
array<R, 3> coord(int idx) {
  array<R, 3> x;
  for (int k = 2; k >= 0; k--) {
    int n = lengths[k];
    x[k] = center(k) + scale(k) * cosine(idx % n, 1, n);
    idx /= n;
  }
  return x;
}
C point(C b, C u, C c, C w, I N, bool proof) {
  auto p = coeff(b, u, c, w);
  C T = 1 - root(p.S) / root(R(N));
  R r = up(R(".0022") + rad(T));
  T = mid(T);
  C U = p.A + p.E + p.S;
  for (I n = N - 1; n >= 1; n--) {
    C al = p.A * n + p.B + n * n;
    C D = U * n - p.V + 2 * n * n - al * T;
    T = (p.E * n + p.F + n * n) / D;
    if (proof) {
      R q = ab(al) * r, gap = ab(D) - q;
      check(gap > 0, "point gap");
      r = up(rad(T) + ab(T) * q / gap);
    }
    T = mid(T);
  }
  return p.V + p.B * (proof ? box(T, r) : T);
}
struct Node {
  int idx;
  I x, y;
};
C frequency(Node v) { return C(R(".43") + R(v.x) / power(10, 21), R(v.y) / power(10, 22)); }
R test(Node v) {
  Precision bits(100);
  auto [b, u, c] = coord(v.idx);
  C w = frequency(v);
  check(ab(w - C(predict(u))) < R0(), "node disk");
  return up(2 * R0() * abs(point(b, u, c, w, 3500, true)) / R(".015"));
}
} // namespace atlas
