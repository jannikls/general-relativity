#pragma once
#include <map>
#include <bit>
#include <flint/flint.h>
#include <fstream>
#include "arb_core.hpp"
#include <iostream>
#include <numeric>
#include <tuple>
using namespace std;
using namespace grproof;
using R = Arb;
using V = vector<R>;
R sq(R x) { return x * x; }
R p4(R x) { return sq(sq(x)); }
R root(R x, int n) {
  R y;
  arb_root_ui(y.v, x.v, n, precision);
  require(y.finite(), "root");
  return y;
}
R ln(R x) {
  R y;
  arb_log(y.v, x.v, precision);
  require(y.finite(), "log");
  return y;
}
R ex(R x) {
  R y;
  arb_exp(y.v, x.v, precision);
  require(y.finite(), "exp");
  return y;
}
R hi(R x) {
  require(x.finite(), "hi");
  return upper(x);
}
R lo(R x) {
  require(x.finite(), "lo");
  return lower(x);
}
R peak(R x, R y) { return hi(x) < hi(y) ? hi(y) : hi(x); }
R small(R x, R y) { return hi(x) < hi(y) ? hi(x) : hi(y); }
R pos(R x) { return peak(x, 0); }
R q(long x, long y) { return R(x) / y; }
void inc(R &x, const R &y) { arb_add(x.v, x.v, y.v, precision); }
void mac(R &x, const R &y, const R &z) { arb_addmul(x.v, y.v, z.v, precision); }
long ceil12(R x) {
  Integer z;
  R t = hi(x * 1000000000000L);
  arf_get_fmpz(z.v, arb_midref(t.v), ARF_RND_CEIL);
  require(fmpz_fits_si(z.v), "decimal");
  return fmpz_get_si(z.v);
}
R dec(long x) { return q(x, 1000000000000L); }
int dim(int a, int b) { return (a + 1) * (b + 1) * (a + b + 2) / 2; }
int id(int a, int b) { return (a + b) * (a + b + 1) / 2 + b; }
int countR(int n) { return id(n + 1, 0); }
constexpr int P = 12, L = 13, H = 26, N = 231;
struct Label {
  int a, b, d, t, c;
};
Label lab[1000];
// Recursion in the SU(3) representation ring: (a,b) = 3 (a-1,b) - (a-2,b+1) -
// (a-1,b-1).
using Rep = map<int, int>;
map<pair<int, int>, Rep> products;
const Rep &mul(int i, int j) {
  if (i > j)
    swap(i, j);
  auto [it, newp] = products.try_emplace({i, j});
  auto &s = it->second;
  if (!newp)
    return s;
  if (!i) {
    s[j] = 1;
    return s;
  }
  auto [a, b, d, t, c] = lab[i];
  bool dual = !a;
  if (dual)
    swap(a, b);
  auto ix = [=](int x, int y) { return dual ? id(y, x) : id(x, y); };
  for (auto [k, m] : mul(ix(a - 1, b), j)) {
    int x = lab[k].a, y = lab[k].b;
    if (dual)
      swap(x, y);
    s[ix(x + 1, y)] += m;
    if (x)
      s[ix(x - 1, y + 1)] += m;
    if (y)
      s[ix(x, y - 1)] += m;
  }
  for (int z : {a > 1 ? ix(a - 2, b + 1) : -1, b ? ix(a - 1, b - 1) : -1})
    if (z >= 0)
      for (auto [k, m] : mul(z, j))
        s[k] -= m;
  long w = 0;
  for (auto h = s.begin(); h != s.end();) {
    auto [k, m] = *h;
    if (!m) {
      h = s.erase(h);
      continue;
    }
    require(m > 0 && lab[k].t == (t + lab[j].t) % 3, "Pieri");
    w += long(lab[k].d) * m;
    ++h;
  }
  require(w == long(d) * lab[j].d, "dimension");
  return s;
}
int mult(int i, int j, int k) {
  auto &s = mul(i, j);
  auto it = s.find(k);
  return it == s.end() ? 0 : it->second;
}
int M(int i, int j, int t) {
  int h = 0;
  for (auto [k, v] : mul(i, t))
    h += v * mult(j, t, k);
  return h;
}
constexpr int K = 120;
V walk[N];
void init() {
  for (int n = 0; n <= 40; n++)
    for (int b = 0; b <= n; b++)
      lab[id(n - b, b)] = {n - b, b, dim(n - b, b), (n + 3 - b * 2 % 3 + 3) % 3,
                           id(b, n - b)};
  V f(countR(K + 1)), g(f.size());
  f[0] = 1;
  for (int k = 0; k <= K; k++) {
    for (int j = 0; j < N; j++)
      walk[j].push_back(f[j]);
    fill(g.begin(), g.end(), R(0));
    for (int a = 0; a <= k; a++)
      for (int b = 0; b + a <= k; b++) {
        auto &x = f[id(a, b)];
        inc(g[id(a + 1, b)], x);
        inc(g[id(a, b + 1)], x);
        if (a) {
          inc(g[id(a - 1, b + 1)], x);
          inc(g[id(a - 1, b)], x);
        }
        if (b) {
          inc(g[id(a + 1, b - 1)], x);
          inc(g[id(a, b - 1)], x);
        }
      }
    swap(f, g);
  }
}
V raw(R b, int n) {
  require(b < 16 && lo(b) > R("-0.0000000001"), "beta");
  V r(n);
  R y = b / 6, t = 1;
  for (int k = 0; k <= K; k++) {
    for (int j = 0; j < min(n, countR(k)); j++)
      mac(r[j], walk[j][k], t);
    t = t * y / (k + 1);
  }
  R err = hi(2 * abs(t) * power(R(6), K + 1));
  for (auto &x : r)
    x = inflate(x, err);
  return r;
}
struct Point {
  V f, u;
  R c, tail, c0;
  Point(R b, int n) : f(raw(b, n)), u(n) {
    c0 = f[0];
    c = raw(2 * b, 1)[0] / sq(c0);
    tail = c;
    for (int i = 0; i < n; i++) {
      u[i] = f[i] / (lab[i].d * c0);
      tail = tail - sq(u[i] * lab[i].d);
    }
    u[0] = 1;
    tail = pos(tail);
  }
};
R invD(R y) {
  R t = ex(y) - 1;
  require(y > 0 && t < q(8, 17), "radius outside quarter");
  return hi(t / (1 + sqrt(1 - sq(t))));
}
R rate(R defect, int d) {
  R r = invD(defect), m = lo(-ln(r) / 2);
  int n = 2;
  for (; n < 180 && !(r < R("1e-32")); ++n) {
    R x = q(n + 1, n), v = r;
    for (int j = 1; j < d; j++)
      v = invD(hi(2 * x * ln(1 + v) - ln(1 + ex(2 * x * ln(v)))));
    r = hi(ex(x * ln(v)));
    m = -peak(-m, ln(r) / (n + 1));
  }
  R c = 0, u = r;
  for (int j = 1; j < d; j++) {
    require(u < q(1, 4), "tail");
    // Uniform derivative majorant, log(1+u)/u <= 1
    c = hi(c + (1 + u) / (1 - u) * (1 + sq(u) - u * ln(u)));
    u = hi(r * ex(c / n));
  }
  require(u < q(1, 4), "tail");
  R g = lo(-ln(r) / n - c / (n - 1));
  require(g > 0, "tail budget");
  return m < g ? m : g;
}
