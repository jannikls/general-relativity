// R3 coupled uniform continuation. Adapted from R2 joint.cpp, modes.cpp and connect.cpp.
// Coupled KNdS, positive spin sector, Zhao's frame.
#include <array>
#include <complex>
#include <grproof/arb_core.hpp>
using namespace grproof;
#include <iostream>
#include <string>
#include <vector>
using std::array;
using Z = Acb;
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
Arb mx(const Arb &a, const Arb &b) {
  Arb z;
  arb_max(z.v, a.v, b.v, precision);
  return z;
}
Arb norm(const V &v) { return mx(abs(v.x), abs(v.y)); }
Arb norm(const Mat &t) { return mx(abs(t.a) + abs(t.b), abs(t.c) + abs(t.d)); }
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
  Z a, b, d, h, M, q, Q, J, kap, eta, km;
  Hole(Z spin, Z inner, Z outer) : a(spin), b(outer), d(inner) {
    h = 1 / (1 + b * b + d * d + b * d + b + d + a * a);
    M = h * (1 + b) * (1 + d) * (b + d) / 2;
    q = h * d * b * (1 + b + d) - a * a;
    Q = sqrt(q);
    J = 1 + h * a * a;
    Z v = M * M - q * (1 - h * a * a);
    Z radicand=v*v+4*a*a*q*q*h;
    require(radicand.re()>0,"square root sheet");
    kap = sqrt(radicand);
    eta = 2 * q / (kap + v);
    km = h * (b - d) * (1 - d) * (1 + b + 2 * d) / (2 * (d * d + a * a));
    require(d.re() > 0 && b.re() > d.re() && b.re() < 1 && a.re() > 0 &&
                q.re() > 0 && (b * b - eta * a * a).re() > 0 && kap.re() > 0,
            "geometry");
  }
  V shoot(Z w, Z l, int m, bool radial, bool right, int digits,bool interior=false) const {
    // t=0 at each center, t=1 at the next center.
    Z start = radial ? (right ? Z(1) : b) : (right ? Z(1) : Z(-1));
    Z end = radial ? (b + Z(1)) / 2 : Z(0);
    if(interior){start=right?d:b;end=(b+d)/2;}
    V y{};
    std::vector<Mat> transfers;
    int j0 = radial ? (right ? 32 : 8) : 32;
    int unit = 256;
    if(radial && !right) unit=8192;
    if(radial && right) j0=16;
    if(interior)unit=256;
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
        bool second = (radial ? !right : (!right && m >= 2));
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
        if((radial ? !right : (!right && m>=2))) N[0].d=0;
        else N[0].a=0;
      }
      auto taylor=[&](V y){
      array<V, 8> hist{};
      hist[0] = y;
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
      }
      return y;
      };
      if(singular)y=taylor(y);
      else {
        V c=taylor({1,0}),d=taylor({0,1});
        transfers.push_back({c.x,d.x,c.y,d.y});
      }
      j = next;
    }
    // Binary splitting of the connection matrices avoids repeated interval wrapping.
    while(transfers.size()>1){
      std::vector<Mat> tmp;
      for(size_t k=0;k<transfers.size();k+=2){
        Mat t=transfers[k];
        if(k+1<transfers.size()){
          Mat u=transfers[k+1];
          V p=u*V{t.a,t.c},q=u*V{t.b,t.d};
          t={p.x,q.x,p.y,q.y};
        }
        tmp.push_back(t);
      }
      transfers.swap(tmp);
    }
    if(!transfers.empty())y=transfers[0]*y;
    return y;
  }
  V eval(Z w, Z l, int m, int digits) const {
    auto det = [&](bool radial) {
      return wedge(shoot(w, l, m, radial, false, digits),
                   shoot(w, l, m, radial, true, digits));
    };
    return {det(false), det(true)};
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
using A=Arb;
Z spinmap(const Hole& bg,Z om,Z l){
   Z a=bg.a;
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
   return K;
}
// Predictor in X=1000(a-.434). All coefficients are exact decimals.
V predictor(Z a,bool derivative=false){
 Z X=1000*a-434;
 const V coefficients[]={
   {Z(A("0.740559540862015256010369"),A("-0.002164173122004334672156")),Z(A("-0.173437627663802531866222"),A("0.006736458140693526206631"))},
   {Z(A("0.001182687270391428861668876190"),A("0.000001650265962463819626788095238")),Z(A("0.005333731675228562353456461905"),A("-0.00001948562364781503396187619048"))},
   {Z(A("-0.000001329782491542179985441666667"),A("0.0000000005532204720693971916666666667")),Z(A("0.000003437653966950644501308333333"),A("0.00000001220038467622635404166666667"))},
   {Z(A("-0.0000000001036396123671290180555555556"),A("0.000000000006371025439463630555555555556")),Z(A("0.0000000001229999581330668847222222222"),A("0.00000000001045497820146650694444444444"))},
   {Z(A("0.0000000000018735137400865"),A("-0.00000000000009311726356927083333333333333")),Z(A("0.0000000000071791903147735625"),A("0.0000000000001810803910348333333333333333"))},
   {Z(A("-0.000000000000003545643728997222222222222222"),A("-0.0000000000000002796875300986111111111111111")),Z(A("0.00000000000003247910468029305555555555556"),A("0.0000000000000006500298400527777777777777778"))},
   {Z(A("0.00000000000000001064805744166666666666666667"),A("0.00000000000000002119586857916666666666666667")),Z(A("-0.00000000000000001270535737083333333333333333"),A("-0.000000000000000068289820375"))},
   {Z(A("-0.0000000000000000002866093609126984126984126984"),A("-0.0000000000000000003313648200396825396825396825")),Z(A("0.000000000000000001040705860317460317460317460"),A("0.000000000000000001219940816468253968253968254"))},
 };
 V out{};
 if(derivative){for(int i=7;i>=1;i--)out.x=out.x*X+(1000*i)*coefficients[i].x;return out;}
 for(int i=7;i>=0;i--)out={out.x*X+coefficients[i].x,out.y*X+coefficients[i].y};
 return out;
}
struct Eval {
 Hole h; V p;
 Eval(Z a):h(a/3,Z(21)/64,Z(1)/3),p(predictor(a)){}
 V exterior(int digits){return h.eval(3*p.x,p.y,2,digits);}
 Z interior(int digits){
   return wedge(h.shoot(3*p.x,p.y,2,true,false,digits,true),
                h.shoot(3*p.x,p.y,2,true,true,digits,true));
 }
 void thicken(A u){p={inflate(p.x,u),inflate(p.y,6*u)};}
};
const int N=32;
using Sample=array<Z,7>;
using Bounds=array<A,3>;
Z root(int i){
 A phase=2*pi()*i/N;
 Z z;arb_sin_cos(acb_imagref(z.v),acb_realref(z.v),phase.v,precision);
 return z;
}
int main(int argc,char**argv){
 try{
   Precision bits(256);
   require(argc==2,"job");
   int i=std::stoi(argv[1]);
   require(0<=i&&i<25,"spin panel");
   A a0=A(".434")+(2*i+1)*A(".00002"),r(".000022"),R(".000176"),H(".00002"),rad("1e-14"),step("1e-15");
   require(r<R&&2*rad<H&&step<H,"radii");
   auto bounds=[&](A t){
     Eval b(inflate(Z(a0),t));
     b.thicken(H);
     V v=b.exterior(25); Z j=b.interior(25);
     return Bounds{upper(abs(v.x)),upper(abs(v.y)),upper(abs(j))};
   };
   Bounds big=bounds(R),small=bounds(r);
   auto samples=parallel_for_deterministic(N,8,[&](size_t k){
     Precision bits(256);
     Eval base(Z(a0)+r*root(k)),w=base,l=base;
     V f=base.exterior(42);
     w.p.x=w.p.x+step;l.p.y=l.p.y+6*step;
     auto derivative=[&](Eval& z){
       V b=(z.exterior(42)-f)/step;
       A c=step/(H*(H-step));
       return V{inflate(b.x,upper(small[0]*c)),inflate(b.y,upper(small[1]*c))};
     };
     V u=derivative(w),v=derivative(l);
     return Sample{f.x,f.y,u.x,u.y,v.x,v.y,base.interior(32)};
   });
   Sample enc{};
   for(int j=0;j<7;j++){
     A B=(j==6?big[2]:big[j%2]);
     if(j>=2&&j<=5)B=B/H;
     A err=2*B*power(r/R,N)/(1-r/R);
     for(int d=0;d<N;d++){
       Z coeff=0;
       for(int k=0;k<N;k++)coeff=coeff+samples[k][j]*root(-(d*k)%N);
       coeff=coeff/N;
       if(d==0)enc[j]=coeff;
       else err=err+abs(coeff);
     }
     enc[j]=inflate(enc[j],upper(err));
   }
   V f{enc[0],enc[1]};
   // Cauchy bound for the derivative of the nonlinear remainder on the tube.
   A lip=4*rad/(H*(H-2*rad));
   for(int j=2;j<=5;j++)enc[j]=inflate(enc[j],upper(lip*small[j%2]));
   Mat J{enc[2],enc[4],enc[3],enc[5]};
   Z a=mid(J.a),b=mid(J.b),c=mid(J.c),d=mid(J.d),den=a*d-b*c;
   Mat M{mid(d/den),mid(-b/den),mid(-c/den),mid(a/den)};
   auto u=M*V{J.a,J.c},v=M*V{J.b,J.d};
   A q=norm(Mat{1-u.x,-v.x,-u.y,1-v.y}),res=norm(M*f)/rad;
   if(!(q<A(".25")&&res<A(".5")&&abs(J.b)>500))
     throw std::runtime_error("contraction q="+q.str()+" residual="+res.str()+" dAl="+abs(J.b).str()+" B="+big[1].str());
   A incoming=abs(inflate(enc[6],upper(small[2]*rad/(H-rad))));
   require(incoming>A("1e-5"),"interior");
   A spin=hull(a0-A(".00002"),a0+A(".00002"));
   Eval tube{Z(spin)};
   tube.thicken(rad);
   auto &bg=tube.h;
   Z om=3*tube.p.x,l=tube.p.y;
   require((bg.d*bg.d-bg.eta*bg.a*bg.a).re()>0,"interior regular");
   for(Z t:{bg.d,bg.b,Z(1)})
     require(((t*t+bg.a*bg.a)*om-2*bg.a*bg.J).re().disjoint_from_zero(),"horizon detuning");
   A K=abs(spinmap(bg,om,l));
   A beta=-om.im()/bg.km.re();
   A width=r-A(".00002"),slope=inflate(predictor(Z(spin),true).x.im(),upper(rad/width));
   A dbeta=-3*slope/bg.km.re()+2*spin*beta*(1/(power(A(63)/64,2)+spin*spin)+bg.h.re()/9);
   if(!(beta>A(".482")&&beta<A(".483")&&dbeta>A(".01")&&dbeta<A(".025")&&K>A(".15")))
     throw std::runtime_error("beta="+beta.str()+" slope="+dbeta.str()+" spinmap="+K.str());
   std::cout<<i;
   for(A t:{a0,beta,dbeta,K,incoming,q,res,abs(J.b)})std::cout<<" "<<t.canonical(12);
   std::cout<<"\n";
   flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
