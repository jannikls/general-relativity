// Four-variable Taylor disks, extending Kerr Leaver closure
#pragma once
#include <grproof/heun_leaver.hpp>
#include <iostream>
#include <sstream>
#include <complex>
namespace atlas {
using namespace std;
using namespace grproof;
using C = Acb;
using R = Arb;
using I = long;

R up(R x) { return upper(x); }
R low(R x) { return lower(x); }
R ab(R x) { return abs(x); }
R ab(C x) { return abs(x); }
C root(C x) { return sqrt(x); }
R root(R x) { return sqrt(x); }
R rad(C x) { return radius(x); }
C box(C x, R r) { return inflate(x, r); }
R dec(string s) { return R(s); }
ostream &operator<<(ostream &o, const R &x) { return o << x.str(10); }
void check(bool q, string s = "failed") {
  if (!q)
    throw runtime_error(s);
}
ostream &operator<<(ostream &o, const C &x) { return o << x.re() << " + i " << x.im(); }

// Scaled Taylor polynomials on the closed unit polydisk, plus a disk error.
// Index 1 is the frequency, 2 the spin coordinate, 3 the mass, 4 charge squared.
constexpr int MAXD = 4, CAP = 70;
struct Table {
  int n = 0, d[CAP]{}, idx[CAP][CAP]{};
  Table() {
    vector<array<int, 4>> v;
    for (int s = 0; s <= MAXD; s++)
      for (int l = 0; l <= s; l++)
        for (int k = 0; k <= s - l; k++)
          for (int j = 0; j <= s - k - l; j++) {
            v.push_back({s - k - j - l, j, k, l});
            d[n++] = s;
          }
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        auto t = v[i];
        for (int k = 0; k < 4; k++)
          t[k] += v[j][k];
        idx[i][j] = find(v.begin(), v.end(), t) - v.begin();
      }
  }
} const tab;
thread_local int len = 70;
struct P {
  C c[CAP];
  R e;
  P(I n = 0) { c[0] = C(n); }
  explicit P(const C &x) { c[0] = x; }
  R norm(int start = 0) const {
    R t;
    for (int i = start; i < len; i++)
      t = t + ab(c[i]);
    return up(t);
  }
  R size() const { return up(norm() + e); }
  C hull() const { return box(c[0], norm(1) + e); }
  void recenter() {
    for (int i = 0; i < len; i++) {
      e = e + rad(c[i]);
      c[i] = mid(c[i]);
    }
    e = up(e);
  }
};
P var(C x, int i, C r) {
  P y(x);
  y.c[i] = r;
  return y;
}
P operator+(const P &a, const P &b) {
  P p;
  for (int i = 0; i < len; i++)
    p.c[i] = a.c[i] + b.c[i];
  p.e = up(a.e + b.e);
  return p;
}
P operator-(const P &a, const P &b) {
  P p;
  for (int i = 0; i < len; i++)
    p.c[i] = a.c[i] - b.c[i];
  p.e = up(a.e + b.e);
  return p;
}
P operator*(const P &a, I n) {
  P p;
  for (int i = 0; i < len; i++)
    p.c[i] = a.c[i] * n;
  p.e = up(a.e * R(abs(n)));
  return p;
}
// Full product residual. Higher orders are summed by homogeneous degree.
R overflow_norm(const P &a, const P &b) {
  R u[MAXD + 1], v[MAXD + 1], r, t;
  int d = tab.d[len - 1];
  for (int i = 1; i < len; i++) {
    int l = tab.d[i];
    u[l] = u[l] + ab(a.c[i]);
    v[l] = v[l] + ab(b.c[i]);
  }
  for (int j = 1; j <= d; j++) {
    t = t + u[d + 1 - j];
    r = r + t * v[j];
  }
  return up(r);
}
P operator*(const P &a, const P &b) {
  P p;
  for (int i = 0; i < len; i++)
    for (int j = 0; j < len && tab.idx[i][j] < len; j++)
      acb_addmul(p.c[tab.idx[i][j]].v, a.c[i].v, b.c[j].v, precision);
  p.e = up(overflow_norm(a, b) + a.e * b.size() + a.norm() * b.e);
  return p;
}
// Solve the formal low-degree convolution, then bound all discarded terms.
P operator/(const P &a, const P &b) {
  R gap = low(ab(b.c[0]) - b.norm(1) - b.e);
  check(gap > 0, "division");
  P p;
  C inv = C(1) / b.c[0];
  for (int i = 0; i < len; i++) {
    p.c[i] = (a.c[i] - p.c[i]) * inv;
    for (int j = 1; j < len && tab.idx[i][j] < len; j++)
      acb_addmul(p.c[tab.idx[i][j]].v, p.c[i].v, b.c[j].v, precision);
  }
  p.e = up((a.e + p.norm() * b.e + overflow_norm(p, b)) / gap);
  p.recenter();
  return p;
}
P root(const P &a) {
  R l = a.c[0].re() - a.norm(1) - a.e;
  check(l > 0, "sqrt");
  P p;
  p.c[0] = root(a.c[0]);
  for (int i = 1; i < len; i++) {
    C v = a.c[i];
    for (int j = 1; j < i; j++)
      for (int k = 1; k < i; k++)
        if (tab.idx[j][k] == i)
          v = v - p.c[j] * p.c[k];
    p.c[i] = v / (p.c[0] * 2);
  }
  R g = root(l) + p.c[0].re() - p.norm(1);
  check(g > 0, "sqrt residual");
  p.e = up((a.e + overflow_norm(p, p)) / g);
  p.recenter();
  return p;
}
C g(I j) { return C(R((j + 1) * (j + 1) - 1) / R((2 * j + 1) * (2 * j + 3))); }
template <class T> T angular(const T &e, int depth, int reps) {
  T z = 2;
  vector<T> d(depth), c(depth);
  for (int i = 0; i < depth; i++) {
    I j = 1 + 2 * i;
    d[i] = T(j * (j + 1)) + e * T(g(j) + g(j - 1));
    c[i] = e * e * T(g(j) * g(j + 1));
  }
  z = T(box(2, R(1) / 2));
  for (int k = 0; k < reps; k++) {
    T v = T(box(0, R(1) / R((1 + 2 * depth) * (2 + 2 * depth) - 3)));
    for (int i = depth - 1; i >= 1; i--)
      v = T(1) / (d[i] - z - c[i] * v);
    z = d[0] - c[0] * v;
  }
  return z;
}
C hull(const P &x) { return x.hull(); }
C hull(const C &x) { return x; }
template <class T> struct Coeff {
  T A, B, V, E, F, S;
};
template <class T> Coeff<T> coeff(T b, T u, T c, T w, int depth = 5, int reps = 5) {
  T p = 1 + b, a = root(1 - b * b - c), k = root((u - w) * (u + w));
  T h = (k - w * w / k), t = k * b * 2;
  T Z = ((p * 2 - c) * w - a) / (b * 2), Q = Z - w * 2, bet = Z * T(C(0, -1)), B = 1 + bet * 2;
  T e = a * a * k * k;
  check(hull(k).re() > 0 && hull(B).re() > 0 && R(1) / 2 > ab(hull(e)), "domain");
  T V = Z * p * w * 4 - u * u * p * p - angular(e, depth, reps) - a * a * w * w + a * w * 2 -
        B * (1 + h + t);
  return {B + 1, B, V, (bet + h) * 2, (bet + h) * (bet + h) + Q * Q, t * 2};
}
P trim(P x, int n) {
  x.e = up(x.e + x.norm(n));
  for (int i = n; i < len; i++)
    x.c[i] = 0;
  return x;
}
Coeff<P> trim(const Coeff<P> &c, int n) {
  return {trim(c.A, n), trim(c.B, n), trim(c.V, n), trim(c.E, n), trim(c.F, n), trim(c.S, n)};
}
P count_disk(const Coeff<P> &all, I N, int order) {
  auto [center, r] =
      Leaver{all.B.hull(), all.V.hull(), all.E.hull(), all.F.hull(), all.S.hull()}.tail(N);
  C fullS = all.S.hull();
  auto c = trim(all, 1);
  len = 1;
  P T(mid(center) - 1);
  T.e = up(r + rad(center));
  P H = c.F + c.V + c.B;
  auto uncertainty = [](const P &p) { return upper(p.norm(1) + p.e + radius(p.c[0])); };
  R h0 = uncertainty(H), s0 = uncertainty(c.S), a0 = uncertainty(c.A), b0 = uncertainty(c.B),
    e0 = uncertainty(c.E), f0 = uncertainty(c.F);
  for (I n = N - 1; n > 2500; n--) {
    C al = mid(c.A.c[0]) * C(n) + mid(c.B.c[0]) + n * n,
      g = mid(c.E.c[0]) * C(n) + mid(c.F.c[0]) + n * n;
    C z = mid(H.c[0]) - mid(c.S.c[0]) * C(n) + al * T.c[0], d = g - z;
    R rg = n * e0 + f0, rz = h0 + n * s0 + (n * a0 + b0) * (abs(T.c[0]) + T.e) + abs(al) * T.e;
    R gap = abs(d) - rg - rz;
    require(gap > 0, "large n");
    C w = z / d;
    T.c[0] = mid(w);
    T.e = upper(radius(w) + (abs(w + 1) * rz + abs(w) * rg) / gap);
    if (n == 3500 || n == 4500)
      check(dec(".0022") > ab(T.c[0] + root(fullS) / C(root(R(n)))) + T.e, "tail snapshot");
  }
  for (I n = 2500; n >= 1; n--) {
    if (n == 2500 || n == 450 || n == 100) {
      len = order;
      int k = n == 2500 ? 5 : n == 450 ? 15 : order;
      c = trim(all, k);
      len = k;
      H = c.F + c.V + c.B;
    }
    // W_n=T_n-1. Let Z=F+V+B-nS+alpha W_{n+1}; W_n=Z/(G_n-Z).
    P al = c.A * n + c.B + n * n, G = c.E * n + c.F + n * n;
    P Z = H - c.S * n + al * T;
    R err = Z.e;
    Z.e = 0;
    P D = G - Z;
    R gap = low(ab(D.c[0]) - D.norm(1) - D.e - err);
    if (!(gap > 0)) {
      cerr << "pole " << n << " " << D.c[0] << " " << D.norm(1) << " " << err << endl;
      check(false);
    }
    T = Z / D;
    T.e = up(T.e + ((T + 1).size()) * err / gap);
  }
  return c.V + c.B * (T + 1);
}

R R0() { return R(".00025"); }
R slope() { return R(".888"); }
R predict(R u) { return R(".434792777") + slope() * (u - R(".448905")); }
R center(int i) { return R(i == 0 ? ".082" : i == 1 ? ".4489" : ".001"); }
R scale(int i) { return R(i == 0 ? ".010" : i == 1 ? ".0035" : ".001"); }
R rho(int i) { return R(i == 0 ? "2.2" : i == 1 ? "2.8" : "21"); }
constexpr int counts[] = {8, 6, 1};
pair<R, R> ellipse(int j, int i) {
  int n = counts[j];
  R h = scale(j), q = rho(j);
  R A = h * (q + 1 / q) / 2, D = h * (q - 1 / q) / 2;
  R v = R(2 * i + 1 - n) / n, m = R(max(0, abs(2 * i + 1 - n) - 1)) / n;
  if (n == 1)
    return {center(j), A + R("1e-10")};
  return {center(j) + A * v, root((A / n) * (A / n) + D * D * (1 - m * m)) + dec("1e-10")};
}
R patch(int j) {
  Precision bits(100);
  auto [b, rb] = ellipse(0, j / (counts[1] * counts[2]));
  auto [u, ru] = ellipse(1, j / counts[2] % counts[1]);
  auto [c, rc] = ellipse(2, j % counts[2]);
  len = 70;
  auto a = coeff(var(b, 2, rb), var(u, 3, ru), var(c, 4, rc),
                 var(predict(u), 1, R0()) + var(0, 3, ru * slope()));
  P f = count_disk(a, 22000, len);
  return ab(f.c[1]) - ab(f.c[0]) - f.norm(2) - f.e;
}

} // namespace atlas
