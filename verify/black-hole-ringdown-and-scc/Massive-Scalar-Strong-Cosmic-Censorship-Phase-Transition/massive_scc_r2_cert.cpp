// Axisymmetric neutral KG. All proof arithmetic is real ball arithmetic
// on the imaginary frequency axis. See the accompanying manuscript for the tail induction.
#include <grproof/ode_taylor.hpp>
#include <sstream>
#include <cstdlib>
#include <iostream>
#include <string>
using namespace grproof;
using A=Arb;
namespace {
struct J { // components: value, d/ds, d/dlambda, d/dgamma
  std::array<A,4> v{};
  J()=default;
  J(const A& x,int i=0) { v[0]=x; if(i) v[i]=1; }
  explicit J(long x):J(A(x)){}
  const A& operator[](int i) const {return v[i];}
};
J operator+(J a,const J& b){for(int i=0;i<4;i++)a.v[i]=a[i]+b[i];return a;}
J operator-(J a,const J& b){for(int i=0;i<4;i++)a.v[i]=a[i]-b[i];return a;}
J operator*(const J& a,const J& b){
  J c(a[0]*b[0]);for(int i=1;i<4;i++)c.v[i]=a[0]*b[i]+a[i]*b[0];return c;
}
J operator*(const A& a,J b){for(A& x:b.v)x=a*x;return b;}
J operator/(const J& a,const J& b){
  J c(a[0]/b[0]);for(int i=1;i<4;i++)c.v[i]=(a[i]-c[0]*b[i])/b[0];return c;
}
A norm(const J& a){return abs(a[0])+(abs(a[1])+abs(a[2])+abs(a[3]))/1024;}
J widen(J a,const A& e){for(int i=0;i<4;i++)a.v[i]=inflate(a[i],i?1024*e:e);return a;}
struct Geo {
  A eps,b, p=1, c=3, d=-(b+p+c), a, aa, L, M, q2, k, kp, kc;
  A H(const A& x)const{return x*x+aa;}
  A D(const A& x)const{return -L*(x-b)*(x-p)*(x-c)*(x-d);}
  A vol(const A& x,const A& y)const{return (y-x)*(x*x+x*y+y*y+aa)/3;}
  Geo(A spin,A e):eps(e),b(1-e),a(spin),aa(a*a){
    L=1/(aa-(b*p+b*c+p*c+d*(b+p+c)));
    M=-L*(b*p*c+d*(b*p+b*c+p*c))/2;
    q2=-L*b*p*c*d-aa;
    k=L*eps*(c-b)*(b-d)/(2*H(b));
    kp=L*eps*(c-p)*(p-d)/(2*H(p));
    kc=L*(c-b)*(c-p)*(c-d)/(2*H(c));
    require(L>0&&q2>0&&M>0&&k>0&&kp>0&&kc>0,"horizon ordering");
  }
};
// Polynomial coefficients in t where x=x0+h*t. D f_tt+B f_t+C f=0.
using P=std::array<A,7>;
P mul(const P& x,const P& y){
  P z{};for(int i=0;i<=6;i++)for(int j=0;j<=6-i;j++)z[i+j]=z[i+j]+x[i]*y[j];return z;
}
P diff(const P& x){P z{};for(int i=0;i<6;i++)z[i]=(i+1)*x[i+1];return z;}
struct Pair{J f,dx;};
J det(const Pair& a,const Pair& b){return a.f*b.dx-a.dx*b.f;}
struct Data {J F,G;};
// For the continuum proof divide the flux by gamma analytically.
// In t=(x-x0)/h, D f'=U z, D z'=V f+W z, U,V,W polynomial.
constexpr int K=9;
struct Sys{
 P D{};std::array<J,K> U{},V{},W{};
 Sys(const Geo& g,A x,A h,int sign,J s,J l,J w,int inner=0,A u=0){
   P r{x,h},r2=mul(r,r);
   if(sign){
     D[0]=-g.L;
     if(inner){
       D=mul(D,P{g.eps*u,h}); D=mul(D,P{g.eps*(u+1),h});
       D=mul(D,P{x-g.c,h}); D=mul(D,P{x-g.d,h});
     }else for(const A& root:{g.p,g.b,g.c,g.d})D=mul(D,P{x-root,h});
     U[0]=h*w;
     for(int i=0;i<3;i++){
       W[i]=(-2*sign*h*(r2[i]+(i==0?g.aa:A(0))))*w;
       J c=J(-2*sign*r[i])+r2[i]*s+(i==0?l:J());
       for(int j=0;j<=4;j++)V[i+j]=V[i+j]+(h*D[j])*c;
     }
   }else{
     P z{},y{};
     for(int i=0;i<=2;i++){z[i]=(i==0?1:0)-r2[i];y[i]=(i==0?1:0)+g.L*g.aa*r2[i];}
     P p=mul(z,y),q=mul(r2,y);D=mul(p,y);
     for(int i=0;i<=4;i++){
       U[i]=(h*y[i])*w;
       J c=y[i]*l-(g.aa*q[i])*s+(g.aa*z[i])*w;
       for(int j=0;j<=4;j++)V[i+j]=V[i+j]-(h*p[j])*c;
     }
   }
 }
};
Pair flow(const Sys& q,Pair y,bool first){
 const int e=first?1:0,N=48;
 if(first)require(arb_is_zero(q.D[0].v)&&norm(q.V[0]).contains_zero()&&arb_is_zero(norm(q.V[0]).v),"singular system");
 A d=abs(q.D[e]),off=0;
 for(int j=1;j<=6-e;j++)off=off+abs(q.D[j+e]);
 for(int j=0;j<K;j++)off=off+(norm(q.U[j])+norm(q.V[j])+norm(q.W[j]))/N;
 require(off<d,"system tail contraction");
 A rho=upper(off/d);
 // Include the diagonal block at singular points in off. Moving it to
 // the left gives (off-diag)/(d-diag) <= off/d when off<d.
 std::array<Pair,K> buf{};buf[0]=y;
 A tol("1e-13");
 for(int n=1;n<=220;n++){
   J a,b;
   for(int j=1;j<=K&&j<=n;j++){
     int m=n-j;auto& u=buf[m%K];
     if(j+e<=6&&m){A c=m*q.D[j+e];a=a-c*u.f;b=b-c*u.dx;}
     int k=j+e-1;
     if(k<K){
       if(k<=2){a=a+q.U[k]*u.dx;b=b+q.W[k]*u.dx;}
       b=b+q.V[k]*u.f;
     }
   }
   J pivot(n*q.D[e]);
   J z=first?b/(pivot-q.W[0]):b/pivot;
   J f=first?(a+q.U[0]*z)/pivot:a/pivot;
   buf[n%K]={f,z};y.f=y.f+f;y.dx=y.dx+z;
   if(n>=N&&n%8==0){
     A E=0;for(auto& u:buf)E=E+norm(u.f)+norm(u.dx);
     A err=upper(K*E/(1-rho));
     if(err<tol)return {widen(y.f,err),widen(y.dx,err)};
   }
 }
 throw std::runtime_error("system convergence");
}
Pair scaled(const Geo& g,A x,const A& end,int sign,J s,J l,J w){
 bool first=true;Pair y{J(1),J(0)};
 for(int i=0;i<100;i++){
   A h=end-x, distance=100;
   auto consider=[&](A t){A z=abs(x-t);if(arb_is_zero(z.v))return;if(z<distance)distance=z;};
   if(sign){consider(g.p);consider(g.c);if(first&&x<2)consider(g.b);}
   else{consider(-1);consider(1);}
   bool last=abs(h)<distance/5;
   if(!last){
     int dir=h>0?1:-1;
     h=dir*mid(distance)*3/16;
     if(first&&sign&&x<2)h=dir*mid(g.eps)*3/16;
   }
   require(arb_is_exact(h.v)&&h.disjoint_from_zero(),"dyadic step");
   y=flow(Sys(g,x,h,sign,s,l,w),y,first);first=false;x=x+h;
   if(last){
     require(arb_equal(x.v,end.v),"system match point");
     if(sign)y.dx=y.dx+(sign*g.H(x))*y.f;
     return y;
   }
 }
 throw std::runtime_error("system steps");
}
Data strip(const Geo& g,A s,A l,A w){
 J S(s,1),L(l,2),W(w,3);
 J G=arb_is_zero(g.aa.v)?L:scaled(g,1,0,0,S,L,W).dx;
 A x=A(3)/2;
 return {det(scaled(g,g.p,x,-1,S,L,W),scaled(g,g.c,x,1,S,L,W)),G};
}
Pair inner(const Geo& g,int side,int sign,J s,J l,J w){
  Pair y{J(1),J(0)};
  A u=side?-1:0;
  // u=(r-1)/eps; retain the exact zeros of both linear factors.
  for(int i=0;i<32;i++){
    A step=i==0?A(1)/8:abs(u+side)*3/16;
    A left=abs(u+A(1)/2);
    if(step>left)step=left;
    if(!side)step=-step;
    y=flow(Sys(g,1+g.eps*u,g.eps*step,sign,s,l,w,1,u),y,!i);
    u=u+step;
    if(arb_is_zero((u+A(1)/2).v)){
      y.dx=y.dx+(sign*g.H(1+g.eps*u))*y.f;
      return y;
    }
  }
  throw std::runtime_error("interior steps");
}
A trans(const Geo& g,A s,A l,A w){
  auto p=inner(g,0,-1,s,l,w),b=inner(g,1,-1,s,l,w),o=inner(g,1,1,s,l,w);
  return det(p,o)[0]/det(b,o)[0];
}
struct Tile { int family,index,n,j,m; };
std::string check(Tile t){
  Precision bits(256);
  auto [family,i,n,j,m]=t;
  A left=family?A(1)/256:0,span=family?A(15)/256:A(9)/20;
  A lo=left+span*i/n,hi=left+span*(i+1)/n;
  A p=hull(lo,hi),b0=A(j)/(2*m),b1=A(j+1)/(2*m);
  A beta=hull(b0,b1);
  Geo g(family?A(0):p,family?p:A(1)/64);
  Geo c(family?A(0):mid(p),family?mid(p):A(1)/64);
  A x=(c.H(1)+c.H(3))/c.vol(1,3),y=c.aa*x/3;
  A w0=c.k*mid(beta),wc=g.k*mid(beta),w=g.k*beta;
  for(int k=0;k<2;k++){
    auto [f,h]=strip(c,x,y,w0);
    A D=f[1]*h[2]-f[2]*h[1];
    x=mid(x+(f[2]*h[0]-f[0]*h[2])/D);y=mid(y+(f[0]*h[1]-f[1]*h[0])/D);
  }
  A rx=A(1)/16,ry=A(1)/128;
  A X=inflate(x,rx),Y=inflate(y,ry);
  auto [f,h]=strip(g,x,y,wc);
  auto [F,G]=strip(g,X,Y,w);
  A D=F[1]*G[2]-F[2]*G[1];
  A xp=(F[2]*G[3]-F[3]*G[2])/D,yp=(F[3]*G[1]-F[1]*G[3])/D;
  A u=x+(F[2]*h[0]-f[0]*G[2])/D,v=y+(f[0]*G[1]-F[1]*h[0])/D;
  A U=u+xp*g.k*(beta-mid(beta)),V=v+yp*g.k*(beta-mid(beta));
  A slope=U+w*xp;
  A T=trans(g,U,V,w);
  std::ostringstream o;
  o<<family<<" "<<i<<" "<<n<<" "<<j<<" "<<m<<" ";
  if(!(abs(U-x)<rx*3/4&&abs(V-y)<ry*3/4&&slope>A(1)/4&&U>A(1)/2&&
       w<g.kp&&w<g.kc&&w<g.k&&G[2].disjoint_from_zero()&&T>A(1)/2&&
       Y*w<1&&g.aa*w*w<A(1)/2)){
      o<<"FAIL x="<<x.str()<<" U="<<U.str()<<" V="<<V.str()<<" y="<<y.str()<<" slope="<<slope.str()<<" T="<<T.str()<<"\n";
      throw std::runtime_error(o.str());
  }
  for(const A& z:{x,y,U,V,slope,T})o<<z.canonical(8)<<" ";
  if(j==m-1){
    A tx=u+xp*g.k*(A(1)/2-mid(beta)),ty=v+yp*g.k*(A(1)/2-mid(beta));
    A t0=trans(g,tx,ty,g.k/2);
    o<<(g.M*sqrt(tx*g.k/2)).canonical(9)<<" "<<(g.M*sqrt(tx/2)).canonical(9)<<" "<<t0.canonical(9);
  }
  return o.str()+"\n";
}
std::string safecheck(Tile t){
 try{return check(t);}catch(const std::exception& e){
 std::ostringstream o;o<<"ERROR "<<t.family<<" "<<t.index<<" "<<t.n<<" "<<t.j<<" "<<t.m<<" "<<e.what()<<"\n";return o.str();}
}
}
int main(int argc,char** argv){
 try{
   if(argc!=7)throw std::runtime_error("args");
   int f=std::stoi(argv[1]),i=std::stoi(argv[2]),n=std::stoi(argv[3]),j=std::stoi(argv[4]),m=std::stoi(argv[5]),count=std::stoi(argv[6]);
   auto rows=parallel_for_deterministic(count,8,[&](size_t k){auto row=check({f,i,n,j+int(k),m});flint_cleanup();return row;});
   for(auto& row:rows)std::cout<<row;
   flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<"FAIL "<<e.what()<<"\n";return 1;}
}
