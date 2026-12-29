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
    if(interior){unit=256;j0=32;}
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
      auto taylor=[&](V y){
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
using Row = array<Arb, 6>;
using Matrix = array<Row, 6>;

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
// Simultaneous KG pole and half-index monopole in cosmological shooting units.
// Real unknowns Re w, (a or Im w), Re L, Im L, mu^2 and L_ground in event units.
struct Joint {
 int m;bool cross; Arb a;
 using Pair=array<V,2>;
 Pair eval(Row x,Arb disk=0,bool uniform=false)const{
   array<Z,6> t;
   for(int j=0;j<6;j++)t[j]=inflate(Z(x[j]),disk);
   Z spin=cross?t[1]:Z(inflate(a,uniform?Arb("1e-60"):Arb(0)));
   Hole h(spin/3,Z(21)/64,Z(1)/3,true,9*t[4]);
   Z om=3*t[0]+ii*(cross?-h.km/2:3*t[1]);
   return {h.eval(om,t[2]+ii*t[3],m,85),h.eval(-ii*h.km/2,t[5],0,85)};
 }
 Row parts(Pair p)const{
   V v=p[0],u=p[1];
   require(u.x.im().contains_zero()&&u.y.im().contains_zero(),"ground reality");
   return {v.x.re(),v.x.im(),v.y.re(),v.y.im(),u.x.re(),u.y.re()};
 }
 Matrix jac(Row x,Arb step, Row err={}, bool uniform=false)const{
   Matrix J{};
   auto vec=parallel_for_deterministic(6,6,[&](size_t j){
     Precision bits(256);
     Row u=x,v=x;u[j]=u[j]+step;v[j]=v[j]-step;
     auto hi=parts(eval(u,0,uniform)),lo=parts(eval(v,0,uniform));
     Row col{};
     for(int i=0;i<6;i++)col[i]=inflate((hi[i]-lo[i])/(2*step),err[i]);
     return col;
   });
   for(int j=0;j<6;j++)for(int i=0;i<6;i++)J[i][j]=vec[j][i];
   // Structural zeros, independent of parameters.
   for(int i=0;i<4;i++)J[i][5]=0;
   for(int i:{4,5})for(int j:{0,1,2,3})if(j!=1||!cross)J[i][j]=0;
   return J;
 }
 void validate(Row x)const{
   for(auto &u:x)u=mid(u);
   for(int n=0;n<7;n++){
     auto y=parts(eval(x));
     auto z=inverse(jac(x,Arb("1e-20")));
     auto d=apply_matrix(z,y); Arb dist=0;
     for(int i=0;i<6;i++){
       dist=mx(dist,abs(mid(d[i])));
       x[i]=mid(x[i]-mid(d[i]));
     }
     if(dist<Arb("1e-25"))break;
   }
   Arb R("1e-10"),rad("1e-35"),step("1e-23");
   auto bounds=eval(x,R,true); Row err{};
   for(int i=0;i<6;i++){
     V u=bounds[i>=4];
     Arb B=upper(abs((i==2||i==3||i==5)?u.y:u.x));
     err[i]=upper(B*(2*step*step/(R*R*R)+48*rad/(R*R)));
   }
   auto J=jac(x,step,err,true),Z0=inverse(J);
   auto residual=apply_matrix(Z0,parts(eval(x,0,true)));
   Arb q=0,r=0;
   for(int i=0;i<6;i++){
     Arb sum=0;
     for(int j=0;j<6;j++){
       Arb v=i==j?1:0;
       for(int k=0;k<6;k++)v=v-Z0[i][k]*J[k][j];
       sum=sum+abs(v);
     }
     q=mx(q,sum);r=mx(r,abs(residual[i])/rad);
   }
   if(!(q<Arb(".25")&&r<Arb(".5")))
     throw std::runtime_error("contraction failed q="+q.str()+" r="+r.str()+" err2="+err[2].str()+" center="+x[0].str(30)+" "+x[1].str(30));
   for(auto &u:x)u=inflate(u,rad);
   auto column=[&](int j){return V{Z(J[0][j],J[1][j]),Z(J[2][j],J[3][j])};};
   Z det=wedge(column(0),column(2));
   require(det.disjoint_from_zero()&&column(2).x.disjoint_from_zero(),"simplicity");
   Arb spin=cross?x[1]:inflate(a,Arb("1e-60"));
   Hole h(Z(spin)/3,Z(21)/64,Z(1)/3,true,9*x[4]);
   Arb km=h.km.re()/3;
   Arb wi=cross?-km/2:x[1];
   Arb beta=cross?Arb(1)/2:-wi/km;
   Arb ds=(J[4][5]*J[5][1]-J[4][1]*J[5][5])/(J[4][4]*J[5][5]-J[4][5]*J[5][4]);
   V along{column(1).x+ds*column(4).x,column(1).y+ds*column(4).y};
   Arb slope=cross?(wedge(along,column(2))/det).im()/km:Arb(0);
   require(!cross||slope<0,"crossing");
   Z omega=3*Z(x[0],wi),lam=Z(x[2],x[3]);
   require((omega*(h.b*h.b+h.a*h.a)-m*h.a*h.J).re()>0&&
           (omega*(h.d*h.d+h.a*h.a)-m*h.a*h.J).re().disjoint_from_zero(),"detuning");
   Z trans=wedge(h.shoot(omega,lam,m,true,false,85,true),h.shoot(omega,lam,m,true,true,85,true));
   require(abs(trans)>Arb("1e-18"),"transmission");
   std::cout<<m<<" "<<cross<<" "<<spin.canonical(23)<<" "<<x[0].canonical(23)<<" "<<wi.canonical(23)<<" "<<lam.canonical(23)<<" "<<beta.canonical(23)<<" "<<slope.canonical(6)<<" "<<q.canonical(10)<<" "<<r.canonical(10)<<" "<<x[4].canonical(23)<<" "<<x[5].canonical(23)<<" "<<(2*x[4]/km).canonical(15)<<" "<<(2*x[5]/km).canonical(15)<<" "<<abs(trans).canonical(21)<<"\n";
 }
};
int main(int argc,char **argv){
 try{
   Precision bits(256);
   require(argc==10,"parameters");
   Joint s{std::stoi(argv[1]),std::stoi(argv[2])!=0,Arb(argv[3])};
   s.validate({Arb(argv[4]),Arb(argv[5]),Arb(argv[6]),Arb(argv[7]),Arb(argv[8]),Arb(argv[9])});
   flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
