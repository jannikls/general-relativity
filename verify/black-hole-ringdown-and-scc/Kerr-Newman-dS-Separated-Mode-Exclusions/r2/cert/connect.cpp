// Interior connection. Inputs from results/modes.txt.
// Coupled KNdS, positive spin sector, Zhao's frame.
#include <array>
#include <complex>
#ifndef SCOUT
#include <grproof/arb_core.hpp>
using namespace grproof;
#endif
#include <iostream>
#include <string>
#include <vector>
using std::array;
#ifdef SCOUT
using Z = std::complex<double>;
Z num(const char *s) { return std::stod(s); }
Z operator*(int n, Z x) { return double(n) * x; }
Z operator+(int n, Z x) { return double(n) + x; }
Z operator-(int n, Z x) { return double(n) - x; }
Z operator/(int n, Z x) { return double(n) / x; }
Z operator/(Z x, int n) { return x / double(n); }
Z operator-(Z x, int n) { return x - double(n); }
Z operator+(Z x, int n) { return x + double(n); }
#else
using Z = Acb;
Z num(const char *s) { return Z(Arb(s)); }
#endif
const Z ii(0, 1);
struct V {
  Z x, y;
};
V operator+(const V &v, const V &b) { return {v.x + b.x, v.y + b.y}; }
V operator-(const V &v, const V &b) { return {v.x - b.x, v.y - b.y}; }
V operator/(const V &v, Z k) { return {v.x / k, v.y / k}; }
Z wedge(const V &v, const V &b) { return v.x * b.y - v.y * b.x; }
struct Mat {
  Z a, b, c, d;
};
Mat operator*(const Z &k, const Mat &t) {
  return {k * t.a, k * t.b, k * t.c, k * t.d};
}
Mat shift(Mat t, const Z &z) {
  t.a = t.a + z;
  t.d = t.d + z;
  return t;
}
V operator*(const Mat &t, const V &v) {
  return {t.a * v.x + t.b * v.y, t.c * v.x + t.d * v.y};
}
#ifndef SCOUT
Arb mx(const Arb &a, const Arb &b) {
  Arb z;
  arb_max(z.v, a.v, b.v, precision);
  return z;
}
Arb norm(const V &v) { return mx(abs(v.x), abs(v.y)); }
Arb norm(const Mat &t) { return mx(abs(t.a) + abs(t.b), abs(t.c) + abs(t.d)); }
#endif
// Polynomial in the dimensionless local step t. Degrees never exceed six.
struct Poly {
  array<Z, 7> c{};
  Poly(Z z = 0) { c[0] = z; }
  Z &operator[](int i) { return c[i]; }
  Z operator[](int i) const { return c[i]; }
};
Poly operator+(Poly x, const Poly &y) {
  for (int i = 0; i <= 6; ++i)
    x[i] = x[i] + y[i];
  return x;
}
Poly operator-(Poly x, const Poly &y) {
  for (int i = 0; i <= 6; ++i)
    x[i] = x[i] - y[i];
  return x;
}
Poly operator*(const Poly &x, const Poly &y) {
  Poly p;
  for (int i = 0; i <= 6; ++i)
    for (int j = 0; j <= 6 - i; ++j)
      p[i + j] = p[i + j] + x[i] * y[j];
  return p;
}
Poly operator*(const Z &x, Poly p) {
  for (auto &u : p.c)
    u = x * u;
  return p;
}
struct Hole {
  Z mu2; bool scalar;
  Z a, b, d, h, M, q, Q, J, kap, eta, km;
  Hole(Z spin, Z inner, Z outer, bool kg=false, Z mass2=0) : mu2(mass2),scalar(kg),a(spin), b(outer), d(inner) {
    h = 1 / (1 + b * b + d * d + b * d + b + d + a * a);
    M = h * (1 + b) * (1 + d) * (b + d) / 2;
    q = h * d * b * (1 + b + d) - a * a;
    Q = sqrt(q);
    J = 1 + h * a * a;
    Z v = M * M - q * (1 - h * a * a);
    kap = sqrt(v * v + 4 * a * a * q * q * h);
    eta = (kap - v) / (2 * a * a * q * h);
    km = h * (b - d) * (1 - d) * (1 + b + 2 * d) / (2 * (d * d + a * a));
#ifndef SCOUT
    require(d.re() > 0 && b.re() > d.re() && b.re() < 1 && a.re() > 0 &&
                q.re() > 0 && (b * b - eta * a * a).re() > 0 && kap.re() > 0,
            "geometry");
#endif
  }
  V shoot(Z w, Z l, int m, bool radial, bool right, int digits) const {
    // t=0 at each center, t=1 at the next center.
    Z start=right?d:b;
    Z end=(b+d)/2;
    V y{};
    int j0 = radial ? (right ? 32 : 8) : 32;
    int unit = 256;
    if(radial && !right) unit=256;
    if(radial && right) j0=16;
    int j = 0;
    while (j < unit) {
      int next =
          std::min(unit, j + (j == 0 ? j0 : std::max(1, j / (radial ? 6 : 3))));
      Z step = (end - start) * (Z(next - j) / unit);
      Poly r(start + (end - start) * (Z(j) / unit));
      r[1] = step;
      Poly r2 = r * r, one(Z(1)), D, F, dp, A, B, C;
      Z z = a * (1 + eta) * w - J * Z(m);
      if (radial) {
        D = h * (r - d) * (r - b) * (one - r) * (r + (1 + b + d));
        dp = Z(2) * (1 - h * a * a) * r - 4 * h * r * r2 - Z(2) * M;
        F = r2 - eta * a * a;
        Poly nu = M * r - q;
        Poly K = Poly(a * J * Z(m)) - w * (r2 + a * a);
        A = (Z(3) / 4 * dp - ii * K) * F - Z(3) * r * D +
            (2 * ii * a * q * z / kap) * D;
        Poly R1 = (3 * ii / (2 * Q)) * (M * (r2 + eta * a * a) - 2 * q * r) +
                  (2 * a * Q * z / kap) * nu;
        Poly f = l * F + (Poly(M * eta * a * a) - q * r) * (Z(1) / Q);
        B = R1 - ii * f;
        C = D * (R1 + ii * f);
      } else {
        D = (one - r2) * (one + h * a * a * r2);
        dp = Z(2) * (h * a * a - 1) * r - 4 * h * a * a * r * r2;
        F = r2 + eta;
        A = (Z(3) / 4 * dp - Poly(J * Z(m)) + a * w * (one - r2)) * F -
            Z(3) * r * D - (2 * q * z / kap) * D;
        Poly T = (3 * M / (2 * Q)) * (r2 - eta) + (2 * M * Q * z / kap) * r;
        Poly f = l * F - M * eta / Q;
        B = T - f;
        C = D * (T + f);
      }
      Poly P = D * F, G = Z(1) / 2 * dp * F - A;
      if (scalar) {
        P=D; B=one;
        Z sig=right ? -1 : 1;
        if(radial){
          A=-ii*sig*(w*(r2+a*a)-a*J*Z(m));
          C=D*(mu2*r2 + l + (2*ii*sig*w)*r);
        }else{
          A=Poly(sig*J*Z(m));
          Poly v=(a*w)*(one-r2);
          C=v*(v-2*J*Z(m))+D*((mu2*a*a)*r2-l);
        }
        G=Z(-1)*A;
      }
      // P(t) t y' = N(t)y, with the simple endpoint zero canceled.
      array<Z, 8> p{};
      array<Mat, 8> N{};
      bool singular = j == 0;
      for (int k = 0; k <= 7; ++k) {
        if (singular) {
          p[k] = k < 6 ? P[k + 1] : Z(0);
          if (k < 7)
            N[k] = step * Mat{A[k], B[k], C[k], G[k]};
        } else {
          p[k] = k < 7 ? P[k] : Z(0);
          if (k)
            N[k] = step * Mat{A[k - 1], B[k - 1], C[k - 1], G[k - 1]};
        }
      }
      Z rho = 0;
      if (singular) {
        N[0].c = 0; // D vanishes identically.
        bool second = !scalar && (radial ? !right : (!right && m >= 2));
        if (second) {
          rho = N[0].d / p[0];
          y = {N[0].b / (N[0].d - N[0].a), 1};
        } else {
          rho = N[0].a / p[0];
          y = {1, 0};
        }
      }
      for (int k = 0; k <= 7; ++k)
        N[k] = shift(N[k], -rho * p[k]);
      if (singular){
        if(!scalar && (radial ? !right : (!right && m>=2))) N[0].d=0;
        else N[0].a=0;
      }
      array<V, 8> hist{};
      hist[0] = y;
#ifndef SCOUT
      Arb goal("1e-" + std::to_string(digits)), weight = Arb(9) / 8;
      Arb sumP = 0, sumN = norm(N[0]), wk = 1;
      for (int k = 1; k <= 7; ++k) {
        wk = wk * weight;
        sumP = sumP + wk * abs(p[k]);
        sumN = sumN + wk * norm(N[k]);
      }
      if (!(sumP < abs(p[0])))
        std::cerr << radial << right << " j=" << j
                  << " ratio=" << (sumP / abs(p[0])).str() << "\n";
      require(sumP < abs(p[0]), "step too large");
      int cap = 4000;
#else
      int cap = digits;
#endif
      for (int n = 1; n <= cap; ++n) {
        V rhs{};
        for (int k = 1; k <= std::min(n, 7); ++k)
          rhs = rhs + shift(N[k], -Z(n - k) * p[k]) * hist[(n - k) % 8];
        Z u = Z(n) * p[0];
        V v;
        if (singular) {
          v.y = rhs.y / (u - N[0].d);
          v.x = (rhs.x + N[0].b * v.y) / (u - N[0].a);
        } else
          v = rhs / u;
        hist[n % 8] = v;
        y = y + v;
#ifndef SCOUT
        if (n % 12 == 0 && norm(v) < goal &&
            sumP + sumN / (n + 1) < abs(p[0])) {
          Arb bound = 0;
          for (const auto &t : hist)
            bound = mx(bound, norm(t));
          if (bound < goal) {
            y = {inflate(y.x, upper(8 * bound)),
                 inflate(y.y, upper(8 * bound))};
            break;
          }
        }
        require(n < cap, "tail unresolved");
#endif
      }
      j = next;
    }
    if(scalar){
      Z sig=right ? -1 : 1;
      Z alpha=radial ? -ii*sig*(w*(end*end+a*a)-a*J*Z(m)):sig*J*Z(m);
      y.y=y.y+alpha*y.x;
    }
    return y;
  }
};

// Polynomial spin map at r=0, ordered E,u,v,w,z,l.
const int rows[][9]={
{0,1,0,0,0,1,0,-1,4},
{3,1,0,0,0,1,0,1,4},
{0,1,0,2,0,1,0,1,4},
{3,1,0,2,0,1,0,-1,4},
{0,1,1,0,0,1,0,-1,2},
{3,1,1,0,0,1,0,1,2},
{0,1,1,2,0,1,0,1,4},
{3,1,1,2,0,1,0,-1,4},
{0,1,2,0,0,1,0,-1,4},
{3,1,2,0,0,1,0,1,4},
{0,2,0,0,0,0,1,1,8},
{3,2,0,0,0,0,1,1,8},
{0,2,0,0,0,0,3,1,16},
{3,2,0,0,0,0,3,1,16},
{1,2,0,0,0,1,2,1,8},
{0,2,0,0,1,0,0,-1,4},
{2,2,0,0,1,0,0,-1,2},
{3,2,0,0,1,0,0,1,4},
{2,2,0,0,1,0,2,-1,8},
{0,2,0,0,1,1,1,1,4},
{3,2,0,0,1,1,1,1,4},
{1,2,0,0,1,2,0,1,2},
{2,2,0,0,2,1,0,-1,2},
{0,2,0,1,0,0,0,1,16},
{3,2,0,1,0,0,0,1,16},
{0,2,0,1,0,0,2,-3,32},
{3,2,0,1,0,0,2,-3,32},
{1,2,0,1,0,1,1,-1,8},
{2,2,0,1,1,0,1,1,8},
{0,2,0,1,1,1,0,-1,8},
{3,2,0,1,1,1,0,-1,8},
{0,2,0,2,0,0,1,-9,64},
{3,2,0,2,0,0,1,-9,64},
{1,2,0,2,0,1,0,-3,32},
{2,2,0,2,1,0,0,19,32},
{0,2,0,3,0,0,0,-5,128},
{3,2,0,3,0,0,0,-5,128},
{0,2,1,0,0,0,1,1,8},
{3,2,1,0,0,0,1,1,8},
{0,2,1,0,0,0,3,1,8},
{3,2,1,0,0,0,3,1,8},
{0,2,1,0,0,1,0,-1,4},
{1,2,1,0,0,1,0,-1,2},
{3,2,1,0,0,1,0,1,4},
{0,2,1,0,0,1,2,1,8},
{1,2,1,0,0,1,2,1,4},
{3,2,1,0,0,1,2,-1,8},
{0,2,1,0,1,0,0,-1,2},
{2,2,1,0,1,0,0,-1,1},
{3,2,1,0,1,0,0,1,2},
{2,2,1,0,1,0,2,-1,4},
{0,2,1,0,1,1,1,1,2},
{3,2,1,0,1,1,1,1,2},
{0,2,1,0,1,2,0,1,2},
{1,2,1,0,1,2,0,1,1},
{3,2,1,0,1,2,0,-1,2},
{2,2,1,0,2,1,0,-1,1},
{0,2,1,1,0,0,0,5,16},
{3,2,1,1,0,0,0,5,16},
{0,2,1,1,0,0,2,-3,16},
{3,2,1,1,0,0,2,-3,16},
{0,2,1,1,0,1,1,-1,8},
{1,2,1,1,0,1,1,-1,4},
{3,2,1,1,0,1,1,1,8},
{2,2,1,1,1,0,1,1,4},
{0,2,1,1,1,1,0,-1,4},
{3,2,1,1,1,1,0,-1,4},
{0,2,1,2,0,0,1,-5,32},
{3,2,1,2,0,0,1,-5,32},
{0,2,1,2,0,1,0,5,32},
{1,2,1,2,0,1,0,-3,16},
{3,2,1,2,0,1,0,-5,32},
{2,2,1,2,1,0,0,11,16},
{0,2,1,3,0,0,0,-1,64},
{3,2,1,3,0,0,0,-1,64},
{0,2,2,0,0,0,1,-1,8},
{3,2,2,0,0,0,1,-1,8},
{0,2,2,0,0,0,3,1,16},
{3,2,2,0,0,0,3,1,16},
{0,2,2,0,0,1,0,-1,2},
{1,2,2,0,0,1,0,-1,1},
{3,2,2,0,0,1,0,1,2},
{0,2,2,0,0,1,2,1,4},
{1,2,2,0,0,1,2,1,8},
{2,2,2,0,0,1,2,1,8},
{3,2,2,0,0,1,2,-1,4},
{0,2,2,0,0,2,1,1,4},
{3,2,2,0,0,2,1,1,4},
{1,2,2,0,0,3,0,1,2},
{0,2,2,0,1,0,0,-1,4},
{2,2,2,0,1,0,0,-1,2},
{3,2,2,0,1,0,0,1,4},
{2,2,2,0,1,0,2,-1,8},
{0,2,2,0,1,1,1,1,4},
{3,2,2,0,1,1,1,1,4},
{0,2,2,0,1,2,0,1,1},
{1,2,2,0,1,2,0,1,2},
{3,2,2,0,1,2,0,-1,1},
{2,2,2,0,2,1,0,-1,2},
{0,2,2,1,0,0,0,7,16},
{3,2,2,1,0,0,0,7,16},
{0,2,2,1,0,0,2,-3,32},
{3,2,2,1,0,0,2,-3,32},
{0,2,2,1,0,1,1,-1,4},
{1,2,2,1,0,1,1,-1,8},
{2,2,2,1,0,1,1,-3,8},
{3,2,2,1,0,1,1,1,4},
{0,2,2,1,0,2,0,-3,8},
{3,2,2,1,0,2,0,-3,8},
{2,2,2,1,1,0,1,1,8},
{0,2,2,1,1,1,0,-1,8},
{3,2,2,1,1,1,0,-1,8},
{0,2,2,2,0,0,1,-1,64},
{3,2,2,2,0,0,1,-1,64},
{0,2,2,2,0,1,0,1,16},
{1,2,2,2,0,1,0,-3,32},
{2,2,2,2,0,1,0,9,32},
{3,2,2,2,0,1,0,-1,16},
{2,2,2,2,1,0,0,3,32},
{0,2,2,3,0,0,0,3,128},
{3,2,2,3,0,0,0,3,128},
{0,2,3,0,0,0,1,-1,8},
{3,2,3,0,0,0,1,-1,8},
{0,2,3,0,0,1,0,-1,4},
{1,2,3,0,0,1,0,-1,2},
{3,2,3,0,0,1,0,1,4},
{0,2,3,0,0,1,2,1,8},
{2,2,3,0,0,1,2,1,4},
{3,2,3,0,0,1,2,-1,8},
{0,2,3,0,0,2,1,1,2},
{3,2,3,0,0,2,1,1,2},
{1,2,3,0,0,3,0,1,1},
{0,2,3,0,1,2,0,1,2},
{3,2,3,0,1,2,0,-1,2},
{0,2,3,1,0,0,0,3,16},
{3,2,3,1,0,0,0,3,16},
{0,2,3,1,0,1,1,-1,8},
{2,2,3,1,0,1,1,-3,4},
{3,2,3,1,0,1,1,1,8},
{0,2,3,1,0,2,0,-3,4},
{3,2,3,1,0,2,0,-3,4},
{0,2,3,2,0,1,0,-3,32},
{2,2,3,2,0,1,0,9,16},
{3,2,3,2,0,1,0,3,32},
{2,2,4,0,0,1,2,1,8},
{0,2,4,0,0,2,1,1,4},
{3,2,4,0,0,2,1,1,4},
{1,2,4,0,0,3,0,1,2},
{2,2,4,1,0,1,1,-3,8},
{0,2,4,1,0,2,0,-3,8},
{3,2,4,1,0,2,0,-3,8},
{2,2,4,2,0,1,0,9,32},
{0,3,0,0,1,0,2,-1,8},
{3,3,0,0,1,0,2,1,8},
{0,3,0,0,2,1,0,-1,2},
{3,3,0,0,2,1,0,1,2},
{0,3,0,1,1,0,1,1,8},
{3,3,0,1,1,0,1,-1,8},
{0,3,0,2,1,0,0,3,32},
{3,3,0,2,1,0,0,-3,32},
{0,3,1,0,0,0,1,1,8},
{3,3,1,0,0,0,1,1,8},
{0,3,1,0,0,0,3,1,16},
{3,3,1,0,0,0,3,1,16},
{1,3,1,0,0,1,2,1,4},
{0,3,1,0,1,0,0,-1,4},
{2,3,1,0,1,0,0,-1,2},
{3,3,1,0,1,0,0,1,4},
{0,3,1,0,1,0,2,-1,4},
{2,3,1,0,1,0,2,-1,4},
{3,3,1,0,1,0,2,1,4},
{0,3,1,0,1,1,1,-1,4},
{3,3,1,0,1,1,1,-1,4},
{0,3,1,0,2,1,0,-1,1},
{3,3,1,0,2,1,0,1,1},
{0,3,1,1,0,0,0,1,16},
{3,3,1,1,0,0,0,1,16},
{0,3,1,1,0,0,2,-3,32},
{3,3,1,1,0,0,2,-3,32},
{0,3,1,1,1,0,1,1,4},
{2,3,1,1,1,0,1,1,2},
{3,3,1,1,1,0,1,-1,4},
{0,3,1,1,1,1,0,1,8},
{3,3,1,1,1,1,0,1,8},
{0,3,1,2,0,0,1,-9,64},
{3,3,1,2,0,0,1,-9,64},
{1,3,1,2,0,1,0,-1,16},
{0,3,1,2,1,0,0,3,16},
{2,3,1,2,1,0,0,5,16},
{3,3,1,2,1,0,0,-3,16},
{0,3,1,3,0,0,0,-5,128},
{3,3,1,3,0,0,0,-5,128},
{0,3,2,0,0,0,1,1,8},
{3,3,2,0,0,0,1,1,8},
{0,3,2,0,0,0,3,1,8},
{3,3,2,0,0,0,3,1,8},
{1,3,2,0,0,1,0,-1,2},
{1,3,2,0,0,1,2,1,2},
{0,3,2,0,1,0,0,-1,2},
{2,3,2,0,1,0,0,-1,1},
{3,3,2,0,1,0,0,1,2},
{0,3,2,0,1,0,2,-1,8},
{2,3,2,0,1,0,2,-1,2},
{3,3,2,0,1,0,2,1,8},
{0,3,2,0,1,1,1,-1,2},
{3,3,2,0,1,1,1,-1,2},
{0,3,2,0,2,1,0,-1,2},
{3,3,2,0,2,1,0,1,2},
{0,3,2,1,0,0,0,5,16},
{3,3,2,1,0,0,0,5,16},
{0,3,2,1,0,0,2,-3,16},
{3,3,2,1,0,0,2,-3,16},
{0,3,2,1,1,0,1,1,8},
{2,3,2,1,1,0,1,1,1},
{3,3,2,1,1,0,1,-1,8},
{0,3,2,1,1,1,0,1,4},
{3,3,2,1,1,1,0,1,4},
{0,3,2,2,0,0,1,-5,32},
{3,3,2,2,0,0,1,-5,32},
{1,3,2,2,0,1,0,-1,8},
{0,3,2,2,1,0,0,3,32},
{2,3,2,2,1,0,0,1,8},
{3,3,2,2,1,0,0,-3,32},
{0,3,2,3,0,0,0,-1,64},
{3,3,2,3,0,0,0,-1,64},
{0,3,3,0,0,0,1,-1,8},
{3,3,3,0,0,0,1,-1,8},
{0,3,3,0,0,0,3,1,16},
{3,3,3,0,0,0,3,1,16},
{1,3,3,0,0,1,0,-1,1},
{1,3,3,0,0,1,2,1,4},
{0,3,3,0,1,0,0,-1,4},
{2,3,3,0,1,0,0,-1,2},
{3,3,3,0,1,0,0,1,4},
{2,3,3,0,1,0,2,-1,4},
{0,3,3,0,1,1,1,-1,4},
{3,3,3,0,1,1,1,-1,4},
{0,3,3,1,0,0,0,7,16},
{3,3,3,1,0,0,0,7,16},
{0,3,3,1,0,0,2,-3,32},
{3,3,3,1,0,0,2,-3,32},
{2,3,3,1,1,0,1,1,2},
{0,3,3,1,1,1,0,1,8},
{3,3,3,1,1,1,0,1,8},
{0,3,3,2,0,0,1,-1,64},
{3,3,3,2,0,0,1,-1,64},
{1,3,3,2,0,1,0,-1,16},
{2,3,3,2,1,0,0,-3,16},
{0,3,3,3,0,0,0,3,128},
{3,3,3,3,0,0,0,3,128},
{0,3,4,0,0,0,1,-1,8},
{3,3,4,0,0,0,1,-1,8},
{1,3,4,0,0,1,0,-1,2},
{0,3,4,1,0,0,0,3,16},
{3,3,4,1,0,0,0,3,16},
{1,4,0,0,1,0,2,-1,8},
{0,4,0,0,2,0,1,1,4},
{3,4,0,0,2,0,1,1,4},
{2,4,0,0,3,0,0,-1,2},
{1,4,0,1,1,0,1,-1,8},
{0,4,0,1,2,0,0,1,8},
{3,4,0,1,2,0,0,1,8},
{1,4,0,2,1,0,0,-1,32},
{1,4,1,0,1,0,2,-1,4},
{0,4,1,0,2,0,1,1,2},
{3,4,1,0,2,0,1,1,2},
{2,4,1,0,3,0,0,-1,1},
{1,4,1,1,1,0,1,-1,4},
{0,4,1,1,2,0,0,1,4},
{3,4,1,1,2,0,0,1,4},
{1,4,1,2,1,0,0,-1,16},
{1,4,2,0,1,0,2,-1,8},
{0,4,2,0,2,0,1,1,4},
{3,4,2,0,2,0,1,1,4},
{2,4,2,0,3,0,0,-1,2},
{1,4,2,1,1,0,1,-1,8},
{0,4,2,1,2,0,0,1,8},
{3,4,2,1,2,0,0,1,8},
{1,4,2,2,1,0,0,-1,32},
};
int main(int argc,char **argv){
 try{
   Precision bits(256);
   require(argc==7,"arguments");
   auto input=[&](int i){return Z(inflate(Arb(argv[i]),Arb("2e-25")));};
   Z a=input(2)/3,om=3*(input(3)+ii*input(4)),l=input(5)+ii*input(6);
   Hole bg(a,Z(21)/64,Z(1)/3);
   require((bg.d*bg.d-bg.eta*a*a).re()>0,"interior regular");
   for(Z t:{bg.d,bg.b,Z(1)})
     require(((t*t+a*a)*om-2*a*bg.J).re().disjoint_from_zero(),"horizon detuning");
   Z z=ii*a*bg.Q*(a*(1+bg.eta)*om-2*bg.J)/bg.kap;
   Z w=ii*bg.Q*om-bg.h*bg.q*z;
   Z E=bg.eta*a*a/bg.q,u=1/bg.eta,v=bg.M/bg.Q;
   array<Z,6> x{E,u,v,w,z,l};array<Z,4> N{};
   for(const auto& row:rows){
     Z t=Z(row[7])/row[8];
     for(int j=0;j<6;j++)for(int k=0;k<row[j+1];k++)t=t*x[j];
     N[row[0]]=N[row[0]]+t;
   }
   Z den=E*(1+u)*(1+E*u),K=(N[0]*N[3]-N[1]*N[2])/(den*den);
   V event=bg.shoot(om,l,2,true,false,72),other=bg.shoot(om,l,2,true,true,72);
   Z det=wedge(event,other);
   require(abs(K)>Arb("1e-12")&&abs(det)>Arb("1e-12"),"nonzero");
   std::cout<<argv[1]<<" "<<abs(K).canonical(16)<<" "<<abs(det).canonical(16)<<"\n";
   flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
