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
    Z start = radial ? (right ? Z(1) : b) : (right ? Z(1) : Z(-1));
    Z end = radial ? (b + Z(1)) / 2 : Z(0);
    V y{};
    int j0 = radial ? (right ? 32 : 8) : 32;
    int unit = 256;
    if(radial && !right) unit=8192;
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
  V eval(Z w, Z l, int m, int digits) const {
    auto det = [&](bool radial) {
      return wedge(shoot(w, l, m, radial, false, digits),
                   shoot(w, l, m, radial, true, digits));
    };
    return {det(false), det(true)};
  }
};
#ifdef SCOUT
extern "C" void evaluate(double a, double inner, double outer, int m,
                         double *input, double *out) {
  V f = Hole(a, inner, outer,m<0,9*input[4])
            .eval(Z(input[0], input[1]), Z(input[2], input[3]), std::abs(m), 64);
  out[0] = f.x.real();
  out[1] = f.x.imag();
  out[2] = f.y.real();
  out[3] = f.y.imag();
}
#else

using Row = array<Arb, 4>;
using Matrix = array<Row, 4>;
Row parts(V v) { return {v.x.re(), v.x.im(), v.y.re(), v.y.im()}; }
template <size_t n> auto inverse(array<array<Arb, n>, n> m) {
  for (auto &r : m)
    for (auto &u : r)
      u = mid(u);
  decltype(m) z{};
  for (size_t j = 0; j < n; ++j)
    z[j][j] = 1;
  for (size_t j = 0; j < n; ++j) {
    size_t p = j;
    for (size_t i = j + 1; i < n; ++i)
      if (abs(m[i][j]) > abs(m[p][j]))
        p = i;
    std::swap(m[p], m[j]);
    std::swap(z[p], z[j]);
    Arb t = m[j][j];
    for (size_t k = 0; k < n; ++k) {
      z[j][k] = z[j][k] / t;
      m[j][k] = m[j][k] / t;
    }
    for (size_t i = 0; i < n; ++i)
      if (i != j) {
        Arb u = m[i][j];
        for (size_t k = 0; k < n; ++k) {
          z[i][k] = z[i][k] - u * z[j][k];
          m[i][k] = m[i][k] - u * m[j][k];
        }
      }
  }
  for (auto &r : z)
    for (auto &v : r)
      v = mid(v);
  return z;
}
template <size_t n>
auto apply_matrix(const array<array<Arb, n>, n> &z, const array<Arb, n> &v) {
  array<Arb, n> b{};
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j)
      b[i] = b[i] + z[i][j] * v[j];
  return b;
}
struct Solve {
 int m;bool cross,orbit; Arb a,mu;
 Arb spread() const { return orbit?Arb("1e-60"):Arb(0); }
 V eval(Row x,Arb disk=0,bool uniform=false)const{
   // t0 and t1 are event frequency parts or Re frequency and spin.
   array<Z,4> t;
   for(int j=0;j<4;j++)t[j]=inflate(Z(x[j]),disk);
   Arb pad=uniform?spread():Arb(0);
   Z spin=cross?t[1]:Z(inflate(a,pad));
   Hole h(spin/3,Z(21)/64,Z(1)/3,m<0,9*Z(inflate(mu,pad)));
   Z om=3*t[0]+ii*(cross?-h.km/2:3*t[1]);
   return h.eval(om,t[2]+ii*t[3],std::abs(m),84);
 }
 Matrix jac(Row x,Arb step, Arb err, bool uniform=false)const{
   Matrix J{};
   for(int j=0;j<4;j++){
     if(j==3||(j==1&&!cross)){
       for(int i:{0,2}){
         J[i][j]=-J[i+1][j-1]; J[i+1][j]=J[i][j-1];
       }
     }else{
       Row u=x,v=x;u[j]=u[j]+step;v[j]=v[j]-step;
       auto grad=parts((eval(u,0,uniform)-eval(v,0,uniform))/(2*step));
       for(int i=0;i<4;i++)J[i][j]=inflate(grad[i],err);
     }
   }
   return J;
 }
 void validate(Row x)const{
   for(auto &u:x)u=mid(u);
   for(int n=0;n<10;n++){
     auto y=parts(eval(x));
     auto z=inverse(jac(x,Arb("1e-20"),0));
     auto d=apply_matrix(z,y); Arb dist=0;
     for(int i=0;i<4;i++){
       dist=mx(dist,abs(mid(d[i])));
       x[i]=mid(x[i]-mid(d[i]));
     }
     if(dist<Arb("1e-26"))break;
   }
   Arb R("1e-7"),rad("1e-34"),step("1e-22");
   Arb B=upper(norm(eval(x,R,true)));
   Arb err=upper(B*(2*step*step/(R*R*R)+32*rad/(R*R)));
   auto J=jac(x,step,err,true),Z0=inverse(J);
   auto residual=apply_matrix(Z0,parts(eval(x,0,true)));
   Arb q=0,r=0;
   for(int i=0;i<4;i++){
     Arb sum=0;
     for(int j=0;j<4;j++){
       Arb v=i==j?1:0;
       for(int k=0;k<4;k++)v=v-Z0[i][k]*J[k][j];
       sum=sum+abs(v);
     }
     q=mx(q,sum);r=mx(r,abs(residual[i])/rad);
   }
   if(!(q<Arb(".25")&&r<Arb(".5")))
     throw std::runtime_error("contraction failed q="+q.str()+" r="+r.str()+" B="+B.str()+" center="+x[0].str(30)+" "+x[1].str(30));
   for(auto &u:x)u=inflate(u,rad);
   auto column=[&](int j){return V{Z(J[0][j],J[1][j]),Z(J[2][j],J[3][j])};};
   Z det=wedge(column(0),column(2));
   require(det.disjoint_from_zero()&&column(2).x.disjoint_from_zero(),"simplicity");
   Arb spin=cross?x[1]:inflate(a,spread());
   Hole h(Z(spin)/3,Z(21)/64,Z(1)/3);
   Arb km=h.km.re()/3;
   Arb wi=cross?-km/2:x[1];
   Arb beta=cross?Arb(1)/2:-wi/km;
   Arb slope=cross?(wedge(column(1),column(2))/det).im()/km:Arb(0);
   require(!cross||slope<0,"crossing");
   require(x[0]>std::abs(m)*(spin/3)*h.J.re()/(3*(h.b*h.b+h.a*h.a).re()),"detuning");
   std::cout<<m<<" "<<cross<<" "<<orbit<<" "<<spin.canonical(25)<<" "<<x[0].canonical(25)<<" "<<wi.canonical(25)<<" "<<x[2].canonical(25)<<" "<<x[3].canonical(25)<<" "<<beta.canonical(25)<<" "<<slope.canonical(8)<<" "<<q.canonical(10)<<" "<<r.canonical(10)<<"\n";
 }
};
int main(int argc,char **argv){
 try{
   Precision bits(256);
   require(argc==10,"parameters");
   Solve s{std::stoi(argv[1]),std::stoi(argv[2])!=0,std::stoi(argv[3])!=0,Arb(argv[4]),Arb(argv[5])};
   s.validate({Arb(argv[6]),Arb(argv[7]),Arb(argv[8]),Arb(argv[9])});
   flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
#endif
