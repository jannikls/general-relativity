// Polar Kerr scalar, M=1. Adapted from earlier calculations. See FLUX.md for enclosure proofs.
#include <grproof/v5/validated_kernel.hpp>
#include <flint/arb_hypgeom.h>
#include <iostream>
#include <sstream>
#include <cmath>
using namespace grproof;
using R=Arb;
using Z=Acb;
using v5::kernel::norm;
const Z I(0,1);
R sq(R x){return x*x;}
R ex(R x){R y; arb_exp(y.v,x.v,precision);return y;}
R ln(R x){R y;require(x>0,"log"); arb_log(y.v,x.v,precision);return y;}
Z cis(R x){Z y;acb_exp(y.v,(I*x).v,precision);return y;}
Z bar(Z x){return {x.re(),-x.im()};}
R n2(Z x){return sq(x.re())+sq(x.im());}
struct State{ Z y,d; };
Z det(State a,State b){return a.y*b.d-a.d*b.y;}
State star(State a){return {bar(a.y),bar(a.d)};}
R positive(R x){require(x>0,"positive");return x;}

// Schur complements for the parity block of the angular Jacobi matrix.
// Compute unnormalized Legendre coefficients (ordinary P_j, not unit vectors).
std::pair<R,R> angular(int l,R C,bool gap=false){
 constexpr int J=62;
 std::array<R,J+1> D,L,U,T;
 auto p=[](int j){return R(j*j)/(4*j*j-1);};
 int last=J-l%2;
 for(int j=l%2;j<=last;j+=2){
  D[j]=j*(j+1)+C*(1-p(j)-p(j+1));
  L[j]=C*j*(j-1)/((2*j-1)*(2*j-3));
  U[j]=C*(j+1)*(j+2)/((2*j+5)*(2*j+3));
 }
 // Eliminate separately towards the target. Count negative pivots
 // (congruence with self-adjoint Jacobi form). No one-level lower truncation.
 auto eval=[&](R E,bool proof,int expected){
  R s=0,b=0;
  int count=0;
  auto sign=[&](R a){
   if(expected<0)return;
   if(a<0)count++;else require(a>0,"pivot at spectral test");
  };
  if(proof) s=hull(0,sq(C)/positive((last+2)*(last+3)-E));
  for(int j=last;j>l;j-=2){
   R a=D[j]-E-s;sign(a);
   T[j]=L[j]/a;
   s=U[j-2]*T[j];
   b=s*(1+b)/a;
  }
  R f=D[l]-E-s, df=-1-b;
  b=s=0;
  for(int j=l%2;j<l;j+=2){
   R a=D[j]-E-s;sign(a);
   T[j]=U[j]/a;
   s=L[j+2]*T[j];
   b=s*(1+b)/a;
  }
  f=f-s;df=df-b;sign(f);
  require(expected<0 || count==expected,"angular index");
  return std::pair(f,df);
 };
 // Floating predictor is disposable. Inertia of the infinite operator below
 // both endpoints is checked with balls independently of this prediction.
 auto dbl=[](const R& x){return arf_get_d(arb_midref(x.v),ARF_RND_NEAR);};
 double lo=l*(l+1),hi=lo+32;
 for(int k=0;k<52;k++){
  double m=(lo+hi)/2,t=0;
  int count=0;
  for(int j=last;j>=0;j-=2){
   double a=dbl(D[j])-m-t;
   if(a<0)count++;
   if(j>=2)t=dbl(U[j-2])*dbl(L[j])/(a==0?1e-50:a);
  }
  if(count>l/2)hi=m;else lo=m;
 }
 R E;arb_set_d(E.v,lo);
 for(int j=0;j<5;j++){
  auto [f,df]=eval(E,false,-1);E=mid(E-f/df);
 }
 R e("1e-68");
 eval(E-e,true,l/2);eval(E+e,true,l/2+1);
 if(gap){
  eval(E-4,true,l/2);eval(E+4,true,l/2+1);
 }
 E=inflate(E,e);
 eval(E,true,-1);
 R sum=1,mass=R(2)/(2*l+1),c=1;
 for(int j=l+2;j<=last;j+=2){
  c=c*T[j];sum=sum+c;mass=mass+2*sq(c)/(2*j+1);
 }
 require(2*C/((last+2)*(last+3)-E)<R(1)/2,"angular ratio");
 sum=inflate(sum,upper(abs(c)));mass=inflate(mass,upper(2*sq(c)));
 c=1;
 for(int j=l-2;j>=0;j-=2){
  c=c*T[j];sum=sum+c;mass=mass+2*sq(c)/(2*j+1);
 }
 return {E,sq(sum)/positive(mass)};
}
static std::string spin;
struct Kerr {
 const R a2=sq(R(spin)),d=sqrt(1-a2),rp=1+d,rm=1-d;
 const R ap=2*pi()*rp/d,am=2*pi()*rm/d,scale=rm/(pi()*sq(d));
 R A(R x)const{return sq(x)+a2;}
 R D(R x)const{return sq(x-1)-sq(d);}
 R travel(R x,R y)const{
  return y-x+rp/d*ln(abs((y-rp)/(x-rp)))-rm/d*ln(abs((y-rm)/(x-rm)));
 }
 // Horizon step y(r) after removal of exp(-i w r_*).
 // major=true returns l1 bounds over |frequency-w|<=delta with |E|<=Emax.
 State root(R x,R h,R w,R E,R delta,bool major)const{
  R W=w+delta;
  R s=2*(x-1);
  Z p=1/sqrt(A(x)),q=0,y=p,dy=0;
  constexpr int N=188;
  Z b=-I*w;
  for(int n=1;n<=N;n++){
   Z c;
   if(major){
    R den=n*positive(abs(s*n-2*I*w*A(x))-2*delta*A(x));
    c=(abs(h)*(n*(n-1)+E+2*W*x*(2*n-1))*p.re()
        +2*W*sq(h)*(n-1)*q.re())/den;
   }else{
    c= -((n*(n-1)-E+2*b*x*(2*n-1))*h*p+2*b*sq(h)*(n-1)*q)/
             (n*(s*n+2*b*A(x)));
   }
   q=std::move(p);p=std::move(c);y=y+p;dy=dy+n*p;
  }
  R rho=R(3)/4;
  require(abs(h)*(1+E/N/N+4*W*x/N)/rho+2*W*sq(h)/N/sq(rho)
            < abs(s)-2*delta*A(x)/N,"root tail");
  R err=upper((norm(p)+rho*norm(q))*rho/(1-rho));
  R errd=err*(N+1/(1-rho)),r=x+h;
  if(major)return {y.re()+err,abs(D(r)/h)*(dy.re()+errd)+W*A(r)*(y.re()+err)};
  return {inflate(y,err),inflate(dy,upper(errd))/h};
 }
 State cov(State a,R x,R w)const{return {a.y,D(x)*a.d-I*w*A(x)*a.y};}
 // Ordinary radial transition with three lags, using scaled coefficients.
 State step(State a,R x,R h,R w,R E,int N)const{
  R D0=D(x),H2=sq(h),q0=h/D0,q1=H2/D0;
  Z b=-2*I*w;
  Z C0=b*A(x)*q0,C1=b*x*q1,C2=b*h*q1;
  R B0=2*(x-1)*q0,B1=-E*q1;
  Z p=a.d*h,q=a.y,u=0,y=q+p,dy=p,t,X,Y,U;
  for(int n=2;n<=N;n++){
   int m=n-1;
   arb_mul_si(acb_realref(X.v),B0.v,m*m,precision);
   arb_mul_si(acb_imagref(X.v),acb_imagref(C0.v),m,precision);
   arb_set(acb_realref(Y.v),B1.v);
   arb_addmul_si(acb_realref(Y.v),q1.v,(m-1)*m,precision);
   arb_mul_si(acb_imagref(Y.v),acb_imagref(C1.v),2*m-1,precision);
   acb_mul(t.v,X.v,p.v,precision);
   acb_addmul(t.v,Y.v,q.v,precision);
   if(m>1){
    arb_mul_si(acb_imagref(U.v),acb_imagref(C2.v),m-1,precision);
    acb_addmul(t.v,U.v,u.v,precision);
   }
   acb_div_si(t.v,t.v,-n*m,precision);
   acb_swap(u.v,q.v); acb_swap(q.v,p.v); acb_swap(p.v,t.v);
   acb_add(y.v,y.v,p.v,precision);acb_addmul_si(dy.v,p.v,n,precision);
  }
  R rho=R(4)/5;
  require((abs(B0)+norm(C0)/N)/rho+
           (q1+abs(B1)/N/N+2*norm(C1)/N)/sq(rho)+norm(C2)/N/power(rho,3)
           <1-R(1)/N,"ordinary tail");
  R er=upper((norm(p)+rho*(norm(q)+rho*norm(u)))*rho/(1-rho));
  return {inflate(y,er),inflate(dy,upper(er*(N+1/(1-rho))))/h};
 }
 State exterior(R w,R E,R R0)const{
  State z=root(rp,d,w,E,0,false);
  R x=rp+d;
  for(int i=0;i<200;i++){
   R h=(x-rp)/5;
   bool last=upper(R0-x)<lower(h);
   if(last) h=R0-x;
   require(h>0,"radial ordering");
   int order=(w*A(x)*h/D(x)<6 ? 72 : 136);
   State e=step({1,0},x,h,w,E,order),f=step({0,1},x,h,w,E,order);
   require((det(e,f)*D(x+h)-D(x)*cis(2*w*travel(x,x+h))).contains_zero(),"matrix determinant");
   z={e.y*z.y+f.y*z.d,e.d*z.y+f.d*z.d};
   if(last)return cov(z,R0,w);
   x=x+h;
  }
  throw std::domain_error("radial path");
 }
 static constexpr int J=60;
 State infinity(R w,R E,R r)const{
  Z p=1,q=0,u=0,y=1,dy=-1;
  for(int n=1;n<=J;n++){
   Z t=((n*(n-1)-E)*p-2*(n-1)*(n-1+I*w*a2)*q/r
                         +a2*(n-2)*(n-1)*u/sq(r))/(2*I*w*r*n);
   u=std::move(q);q=std::move(p);p=std::move(t);
   y=y+p;dy=dy-(n+1)*p;
  }
  return {y/r,D(r)*dy/sq(r)+I*w*A(r)*y/r};
 }
 // DCT samples of analytic functions. Infinity here is ONLY the finite polynomial.
 using Row=std::array<Z,5>;
 Row sample(int l,R w,R r)const{
  auto [E,S]=angular(l,a2*sq(w));
  auto f=cov(root(rp,-d,w,E,0,false),1,w);
  auto g=cov(root(rm,d,w,E,0,false),1,w);
  Z U=det(f,star(g))/(2*I*w),B=det(g,f)/(2*I*w);
  require((n2(U)-n2(B)-1).contains_zero(),"inner current");
  if(r<1)return {S,U,B,1,0};
  State h=exterior(w,E,r),o=infinity(w,E,r);
  Z den=det(h,o),num=-det(star(h),o)*cis(2*w*travel(1,r));
  require(den.disjoint_from_zero(),"exterior W");
  return {S,U,B,den,num};
 }
 // Bound the J-term polynomial on a disk, and the unexpanded residual
 // on a real interval. Arguments wlo and W bound |frequency| below/above.
 std::array<R,3> jost(R wlo,R W,R E,R r)const{
  R p=1,q=0,u=0,y=1,dy=1,cost=0;
  for(int n=1;n<=J+3;n++){
   R v=(n*(n-1)+E)*p+2*(n-1)*(n-1+W*a2)*q/r
                         +a2*std::abs((n-2)*(n-1))*u/sq(r);
   u=q;q=p;
   if(n<=J){p=v/(2*wlo*r*n);y=y+p;dy=dy+(n+1)*p;}
   else{p=0;cost=cost+v/(n*r);}
  }
  return {y/r,D(r)*dy/sq(r)+W*A(r)*y/r,cost};
 }
 R refl_error(int l,R a,R b,R r)const{
  R E=l*(l+1)+a2*sq(b);
  R T=(E+3)/(a*r);
  R eta=jost(a,b,E,r)[2]/a*ex(2*T);
  return upper(2*eta/positive(1-2*eta));
 }
 // Upper bounds for holomorphic extensions of the five DCT columns.
 std::array<R,5> majorants(int l,R w,R delta,R r)const{
  R W=w+delta,m=positive(w-delta),C=a2*sq(W),E=l*(l+1)+C;
  angular(l,a2*sq(w),true);
  R radius=R(19)/10;
  R angular_bound=radius/positive(radius-a2*delta*(2*w+delta)/2)*sq(1+E+C);
  auto f=root(rp,-d,w,E,delta,true),g=root(rm,d,w,E,delta,true);
  R interior=(f.y.re()*g.d.re()+f.d.re()*g.y.re())/(2*m);
  if(r<1)return {angular_bound,interior,interior,1,0};
  R x=rp+d,H=sqrt(D(x)),H1=sqrt(D(r)),n=l+R(1)/2;
  auto h=root(rp,d,w,E,delta,true);
  R lambda=n+w*A(x)/H,L=n+w*A(r)/H1;
  R init=(lambda+(x-1)/(2*H))*sqrt(H)*h.y.re()+h.d.re()/sqrt(H);
  R length=ln((r-1+H1)/(x-1+H)),t=travel(x,r);
  R expcost=(n+(C+sq(d)/(4*sq(H)))/(2*n))*length+
               (delta+sq(delta)/(2*w))*t;
  // Include variation of lambda, and the phase at both ends.
  R v=init*L/n*ex(expcost+delta*(t+2*abs(travel(1,x))));
  auto o=jost(m,W,E,r);
  R bound=v*(sqrt(H1)*o[0]*(1+(r-1)/(2*H1*L))+o[1]/(sqrt(H1)*L));
  return {angular_bound,interior,interior,bound,bound};
 }
};
R edge(int j){
 if(j<=57) return R("1e-10")*power(R(3)/2,j);
 if(j<=64)return edge(57)+(R(5)/2-edge(57))*(j-57)/7;
 return R(5)/2+R(j-64)*53/270;
}
struct Cell:Kerr{
 int l,N;
 R a,b,c,h,r,delta,err;
 std::array<R,5> bound;
 Cell(int ell,int j):l(ell),a(edge(j)),b(edge(j+1)),c((a+b)/2),h((b-a)/2),
   r(j>=64?R(0):R(34+l)/a),delta(h*17/8),err(j>=64?R(1):refl_error(l,a,b,r)),bound(majorants(l,c,delta,r)){
  N=20;
  // Absolute interpolation errors on unit interval. Exterior scale at low w is w^-l.
  while(!(bound[0]*8 < power(4,N)*R("1e-21") &&
          bound[1]*8 < power(4,N)*R("1e-21") &&
          bound[3]*8*(r<1?R(1):power(c,l)) < power(4,N)*R("1e-21"))){
   N+=2;require(N<300,"ellipse");
  }
 }
};
// Finite polynomial plus an absolute uniform remainder on [-1,1].
struct Split{};
struct Model {
 static constexpr int K=28;
 AcbPoly p;
 R e=0;
 Model()=default;
 explicit Model(R x){set(0,x);}
 Z get(int i)const{Z z;acb_poly_get_coeff_acb(z.v,p.v,i);return z;}
 void set(int i,Z z){acb_poly_set_coeff_acb(p.v,i,z.v);}
 int size()const{return acb_poly_length(p.v);}
 R tail(int start=0)const{
  R v=e;for(int j=start;j<size();++j)v=v+norm(get(j));return upper(v);
 }
 void trim(){e=tail(K+1);acb_poly_truncate(p.v,K+1);}
 R remainder()const{
  R v=e;for(int j=0;j<size();++j){Z u=get(j);v=v+norm(u-mid(u));}return upper(v);
 }
 Z at(R t)const{
  require(abs(t)<1,"evaluation domain");
  Z z;acb_poly_evaluate(z.v,p.v,Z(t).v,precision);return inflate(z,upper(e));
 }
 Model conj()const{
  Model z;z.e=e;for(int i=0;i<size();++i)z.set(i,bar(get(i)));return z;
 }
 Model restrict_to(R x,R t)const{
  Model z;
  acb_poly_taylor_shift(z.p.v,p.v,Z(x).v,precision);
  R a=1;for(int i=0;i<size();i++){z.set(i,z.get(i)*a);a=a*t;}
  z.e=e;z.trim();return z;
 }
 friend Model operator+(const Model& a,const Model& b){
  Model z;acb_poly_add(z.p.v,a.p.v,b.p.v,precision);z.e=a.e+b.e;return z;
 }
 friend Model operator-(const Model& a,const Model& b){
  Model z;acb_poly_sub(z.p.v,a.p.v,b.p.v,precision);z.e=a.e+b.e;return z;
 }
 friend Model operator*(const Model& a,const Model& b){
  Model z;acb_poly_mul(z.p.v,a.p.v,b.p.v,precision);
  z.e=a.e*b.tail()+b.e*a.tail();z.trim();return z;
 }
 friend Model operator/(const Model& a,const Model& b){
  R gap=lower(abs(b.get(0)))-b.tail(1);
  if(!(gap>0))throw Split{};
  Model z;acb_poly_div_series(z.p.v,a.p.v,b.p.v,K+1,precision);
  z.e=upper((a-b*z).tail()/gap);return z;
 }
 Model square_norm()const{return (*this)*conj();}
 R average()const{
  Z z=0;
  for(int j=0;j<size();j+=2)z=z+get(j)/(j+1);
  require(inflate(z.im(),upper(e)).contains_zero(),"real average");
  return inflate(z.re(),upper(e));
 }
};
Model thermal(R alpha,R c,R t){
 Model z;
 R a=ex(-alpha*c);
 for(int j=0;j<=Model::K;j++){
  z.set(j,a);a=-a*alpha*t/(j+1);
 }
 z.e=upper(abs(a)*ex(alpha*t));return z;
}
struct Integral:Cell{
 std::array<Model,5> col;
 int leaves=0;
 R max_res=0,max_abs=0,max_rho=0;
 Integral(int l,int j):Cell(l,j){
  std::vector<R> ct(4*N);
  for(int i=0;i<4*N;i++)arb_cos_pi(ct[i].v,(R(i)/(2*N)).v,precision);
  std::vector<Row> q;
  for(int i=0;i<N;i++)q.push_back(sample(l,c+h*ct[2*i+1],r));
  // Discrete cosine transform at Chebyshev roots, then exact basis change in balls.
  AcbPoly prev,cur;
  acb_poly_set_coeff_si(cur.v,0,1);
  for(int k=0;k<N;k++){
   Row coef{};
   for(int i=0;i<N;i++){
    auto &v=ct[((2*i+1)*k)%(4*N)];
    for(int m=0;m<5;m++)acb_addmul_arb(coef[m].v,q[i][m].v,v.v,precision);
   }
   for(int m=0;m<5;m++){
    Z u=coef[m]*(k?2:1)/N;
    col[m].e=col[m].e+norm(u-mid(u));
    AcbPoly term;
    acb_poly_scalar_mul(term.v,cur.v,mid(u).v,precision);
    acb_poly_add(col[m].p.v,col[m].p.v,term.v,precision);
   }
   AcbPoly next;
   acb_poly_shift_left(next.v,cur.v,1);
   if(k)acb_poly_add(next.v,next.v,next.v,precision);
   acb_poly_sub(next.v,next.v,prev.v,precision);
   prev=std::move(cur);cur=std::move(next);
  }
  for(int m=0;m<5;m++)col[m].e=upper(col[m].e+8*bound[m]/power(4,N));
 }
 R integral(R x,R t,int depth){
  require(depth<15,"frequency subdivision");
  try{
   R center=c+h*x,width=h*t;
   auto S=col[0].restrict_to(x,t),U=col[1].restrict_to(x,t),B=col[2].restrict_to(x,t);
   auto rho=col[4].restrict_to(x,t)/col[3].restrict_to(x,t);
   rho.e=upper(rho.e+err);
   Model w(center);w.set(1,width);
   Model z=thermal(ap,center,width),H=thermal(am,center,width),one(R(1));
   auto P=one-z*z,M=one-H*H;
   // Single correlated numerator PRIOR to division by the thermal factors.
   auto num=M*(B.conj()+z*rho*U).square_norm()-H*H*P;
   auto value=Model(2*scale)*w*S*num/(P*M);
   R avg=value.average();
   if(!(upper(avg)-lower(avg)<R("9e-16")))throw Split{};
   // Jdiff=(zh*w*tau-J)/w^2. The real divisor is uniformly positive.
   R divisor=(center-width)*ex(-(ap+am)*(center+width));
   max_res=std::max(max_res,upper(num.remainder()/divisor));
   max_abs=std::max(max_abs,upper(num.tail()/divisor));
   max_rho=std::max(max_rho,rho.remainder());
   leaves++;
   return 2*width*avg;
  }catch(const Split&){
   R s=t/2;
   auto left=integral(x-s,s,depth+1);
   return left+integral(x+s,s,depth+1);
  }
 }
 std::string run(int j){
  R value=integral(0,1,0);
  std::ostringstream s;
  s<<l<<" "<<j<<" "<<N<<" "<<leaves<<" "<<value.canonical(32)
   <<" "<<err.canonical(36)<<" "<<max_rho.canonical(28)<<" "
   <<max_res.canonical(28)<<" "<<max_abs.canonical(28)<<"\n";
  return s.str();
 }
};
int main(int argc,char** argv){
 try{
  Precision bits(320); require(argc==2,"job");
  std::istringstream s(argv[1]);int l,j,count;
  require(bool(s>>spin>>l>>j>>count) && l>=0 && l<=20 && j>=16 && j<120 && count>=1 && count<=120-j,"input");
  for(int k=j;k<j+count;k++)std::cout<<spin<<" "<<Integral(l,k).run(k)<<std::flush;
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
