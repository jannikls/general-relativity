// Scalar Kerr, M=1. Radial propagation and polynomial machinery.
#include <validated_kernel.hpp>
#include <flint/arb_hypgeom.h>
#include <iostream>
#include <sstream>
#include <cmath>
using namespace enclosure;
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


constexpr int angles=1;
using Angular=std::array<R,angles>;
using Row=std::array<Z,angles+3>; // S², pA, D, (f p conj(B) D + g N p A)/q
using Bounds=std::array<R,angles+3>;
constexpr int Jang=40;
struct Basis {
 int m;
 std::array<Angular,Jang+1> values{};
 std::array<R,Jang+3> a{};
 Basis(int mm):m(std::abs(mm)){
  Angular x={(sqrt(R(6))+sqrt(R(2)))/4};
  for(int j=m+1;j<=Jang+2;j++)a[j]=sqrt(R(j*j-m*m)/(4*j*j-1));
  for(int i=0;i<angles;i++){
   R P=1/sqrt(R(2));
   for(int k=1;k<=m;k++)P=P*sqrt(R(2*k+1)/(2*k))*sqrt(1-sq(x[i]));
   values[m][i]=P;
   for(int j=m;j<Jang;j++)
    values[j+1][i]=(x[i]*values[j][i]-(j==m?R(0):a[j]*values[j-1][i]))/a[j+1];
  }
 }
 std::pair<R,Angular> solve(int l,R C,bool gap=false)const{
  std::array<R,Jang+1> D,L,U,T;
  int start=m+(l-m)%2,last=Jang-l%2,idx=(l-m)/2;
  for(int j=start;j<=last;j+=2){
   D[j]=j*(j+1)+C*(1-sq(a[j])-sq(a[j+1]));
   if(j>start)L[j]=U[j-2]=C*a[j]*a[j-1];
  }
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
  for(int j=start;j<l;j+=2){
   R a=D[j]-E-s;sign(a);
   T[j]=U[j]/a;
   s=L[j+2]*T[j];
   b=s*(1+b)/a;
  }
  f=f-s;df=df-b;sign(f);
  require(expected<0 || count==expected,"angular index");
  return std::pair(f,df);
 };

  auto dbl=[](const R& x){return arf_get_d(arb_midref(x.v),ARF_RND_NEAR);};
  double lo=l*(l+1),hi=lo+dbl(C)+1;
  for(int n=0;n<48;n++){
   double e=(lo+hi)/2,t=0;
   int count=0;
   for(int j=last;j>=start;j-=2){
    double p=dbl(D[j])-e-t;
    if(p<0)count++;
    if(j>start)t=dbl(L[j])*dbl(L[j])/(p==0?1e-50:p);
   }
   if(count>idx)hi=e;else lo=e;
  }
  R E;arb_set_d(E.v,lo);
  for(int j=0;j<7;j++){
   auto [f,df]=eval(E,false,-1);E=mid(E-f/df);
  }
  R e("1e-49");
  eval(E-e,true,idx);eval(E+e,true,idx+1);
  if(gap){
   eval(E-3,true,idx);eval(E+3,true,idx+1);
  }
  E=inflate(E,e);
  eval(E,true,-1);
  Angular sum=values[l];R mass=1;
  for(int step:{-2,2}){
   R c=1;
   for(int j=l+step;j>=start&&j<=last;j+=step){
    c=c*T[j];mass=mass+sq(c);
    for(int i=0;i<angles;i++)sum[i]=sum[i]+c*values[j][i];
   }
   if(step==2){
    require(C/positive((last+2)*(last+3)-E)<R(1)/4,"angular ratio");
    for(auto &s:sum)s=inflate(s,upper(10*abs(c)));
    mass=inflate(mass,upper(sq(c)));
   }
  }
  for(int i=0;i<angles;i++){
   sum[i]=sq(sum[i])/positive(mass);
  }
  return {E,sum};
 }
};
static std::string spin;
static int az;
struct Kerr: Basis {
 const R a2=sq(R(spin)),ma=R(spin)*az,d=sqrt(1-a2),rp=1+d,rm=1-d;
 const R ap=2*pi()*rp/d,am=2*pi()*rm/d,scale=1/(16*sq(pi())*rm);
 const R wp=ma/(2*rp),wm=ma/(2*rm);
 Kerr():Basis(az){}
 R K(R r,R w)const{return w*A(r)-ma;}
 R phase(R x,R y,R w)const{
  return w*travel(x,y)-ma/(2*d)*ln(abs((y-rp)*(x-rm)/((x-rp)*(y-rm))));
 }
 R A(R x)const{return sq(x)+a2;}
 R D(R x)const{return sq(x-1)-sq(d);}
 R travel(R x,R y)const{
  return y-x+rp/d*ln(abs((y-rp)/(x-rp)))-rm/d*ln(abs((y-rm)/(x-rm)));
 }
 // Horizon step y(r) after removal of exp(-i phase).
 // major=true returns l1 bounds over |frequency-w|<=delta with |E|<=Emax.
 State root(R x,R h,R w,R E,R delta,bool major)const{
  R W=w+delta;
  R s=2*(x-1);
  Z p=1/sqrt(A(x)),q=0,y=p,dy=0;
  constexpr int N=157;
  Z b=-I*w;
  for(int n=1;n<=N;n++){
   Z c;
   if(major){
    R den=n*positive(abs(s*n-2*I*K(x,w))-2*delta*A(x));
    c=(abs(h)*(n*(n-1)+E+2*W*x*(2*n-1))*p.re()
        +2*W*sq(h)*(n-1)*q.re())/den;
   }else{
    c= -((n*(n-1)-E+2*b*x*(2*n-1))*h*p+2*b*sq(h)*(n-1)*q)/
             (n*(s*n+2*b*A(x)+2*I*ma));
   }
   q=std::move(p);p=std::move(c);y=y+p;dy=dy+n*p;
  }
  R rho=R(3)/4;
  require(abs(h)*(1+E/N/N+4*W*x/N)/rho+2*W*sq(h)/N/sq(rho)
            < abs(s)-2*delta*A(x)/N,"root tail");
  R err=upper((norm(p)+rho*norm(q))*rho/(1-rho));
  R errd=err*(N+1/(1-rho)),r=x+h;
  if(major)return {y.re()+err,abs(D(r)/h)*(dy.re()+errd)+(W*A(r)+abs(ma))*(y.re()+err)};
  return {inflate(y,err),inflate(dy,upper(errd))/h};
 }
 State cov(State a,R x,R w)const{return {a.y,D(x)*a.d-I*K(x,w)*a.y};}
 // Ordinary radial transition with three lags, using scaled coefficients.
 State step(State a,R x,R h,R w,R E,int N)const{
  R D0=D(x),H2=sq(h),q0=h/D0,q1=H2/D0;
  Z b=-2*I*w;
  Z C0=(b*A(x)+2*I*ma)*q0,C1=b*x*q1,C2=b*h*q1;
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
   int order=(w*A(x)*h/D(x)<6 ? 84 : 145);
   State e=step({1,0},x,h,w,E,order),f=step({0,1},x,h,w,E,order);
   require((det(e,f)*D(x+h)-D(x)*cis(2*phase(x,x+h,w))).contains_zero(),"matrix determinant");
   z={e.y*z.y+f.y*z.d,e.d*z.y+f.d*z.d};
   if(last)return cov(z,R0,w);
   x=x+h;
  }
  throw std::domain_error("radial path");
 }
 static constexpr int J=50;
 State infinity(R w,R E,R r)const{
  Z p=1,q=0,u=0,y=1,dy=-1;
  for(int n=1;n<=J;n++){
   Z t=((n*(n-1)-E)*p-2*(n-1)*(n-1+I*(w*a2-ma))*q/r
                         +a2*(n-2)*(n-1)*u/sq(r))/(2*I*w*r*n);
   u=std::move(q);q=std::move(p);p=std::move(t);
   y=y+p;dy=dy-(n+1)*p;
  }
  return {y/r,D(r)*dy/sq(r)+I*K(r,w)*y/r};
 }

 Row sample(int l,R w,R r,bool neg)const{
  auto [eig,S]=solve(l,a2*sq(w));
  R E=eig-2*ma*w,q=w-wp,p=w-wm;
  auto f=cov(root(rp,-d,w,E,0,false),1,w);
  auto g=cov(root(rm,d,w,E,0,false),1,w);
  Z U=det(f,star(g))/(2*I),X=bar(det(g,f)/(2*I));
  require((n2(U)-n2(X)-p*q).contains_zero(),"inner current");
  Z den=1,num=0;
  if(r>1){
   State h=exterior(w,E,r),o=infinity(w,E,r);
   den=det(h,o);num=-det(star(h),o)*cis(2*phase(1,r,w));
   require(den.disjoint_from_zero(),"exterior W");
  }
  Row row;
  for(int i=0;i<angles;i++)row[i]=S[i];
  row[angles]=U;row[angles+1]=den;
  row[angles+2]=(neg?ex(ap*q)*X*den+num*U:X*den+ex(-ap*q)*num*U)/q;
  return row;
 }
 // Bound the J-term polynomial on a disk, and the unexpanded residual
 // on a real interval. Arguments wlo and W bound |frequency| below/above.
 std::array<R,3> jost(R wlo,R W,R E,R r)const{
  R p=1,q=0,u=0,y=1,dy=1,cost=0;
  for(int n=1;n<=J+3;n++){
   R v=(n*(n-1)+E)*p+2*(n-1)*(n-1+W*a2+abs(ma))*q/r
                         +a2*std::abs((n-2)*(n-1))*u/sq(r);
   u=q;q=p;
   if(n<=J){p=v/(2*wlo*r*n);y=y+p;dy=dy+(n+1)*p;}
   else{p=0;cost=cost+v/(n*r);}
  }
  return {y/r,D(r)*dy/sq(r)+(W*A(r)+abs(ma))*y/r,cost};
 }

 R jost_error(int l,R a,R b,R r)const{
  R E=l*(l+1)+a2*sq(b)+2*abs(ma)*b;
  require(r>4,"far radius");
  R T=(E+3+4*abs(ma)*b+2*sq(ma/r))/(a*r);
  return upper(jost(a,b,E,r)[2]/a*ex(2*T));
 }
 Bounds majorants(int l,R w,R delta,R r,bool neg)const{
  R W=w+delta,lo=positive(w-delta),C=a2*sq(W),E=l*(l+1)+C+2*abs(ma)*W;
  R radius=R(14)/10;
  solve(l,a2*sq(w),true);
  R angular_bound=radius/positive(radius-a2*delta*(2*w+delta)/2)*sq(1+E+C);
  auto f=root(rp,-d,w,E,delta,true),g=root(rm,d,w,E,delta,true);
  R interior=(f.y.re()*g.d.re()+f.d.re()*g.y.re())/2;
  R bound=1;
  if(r>1){
   R x=rp+d,H=sqrt(D(x)),H1=sqrt(D(r)),n=l+R(1)/2;
   auto h=root(rp,d,w,E,delta,true);
   R lambda=n+w*A(x)/H,L=n+w*A(r)/H1;
   R init=(lambda+(x-1)/(2*H))*sqrt(H)*h.y.re()+h.d.re()/sqrt(H);
   R length=ln((r-1+H1)/(x-1+H)),t=travel(x,r);
   R ir=((x-1)/H-1)/sq(d);
   R extra=(4*abs(ma)*W*(ir+1/H)+(sq(ma)+sq(d)/4)*ir)/(2*n);
   R expcost=(n+C/(2*n))*length+extra+(delta+sq(delta)/(2*w))*t;
   R v=init*L/n*ex(expcost+delta*(t+2*abs(travel(1,x))));
   auto o=jost(lo,W,E,r);
   bound=v*(sqrt(H1)*o[0]*(1+(r-1)/(2*H1*L))+o[1]/(sqrt(H1)*L));
  }else require(w-wp>delta,"vacuum disk");
  Bounds res;
  for(int i=0;i<angles;i++)res[i]=angular_bound;
  res[angles]=interior;res[angles+1]=bound;
  R div=positive(abs(abs(w-wp)-delta));
  res[angles+2]=interior*bound*(1+ex(ap*(delta+(neg?w-wp:wp-w))))/div;
  return res;
 }
};
// Deliberately reconstruct the two-horizon trace from the radial waves,
// without the periodic norm or the barrier comparison in gain.cpp.
void probe(int ell,int mm,int w100){
 az=mm;
 Kerr k;
 R w=R(w100)/100, r=(50+ell)/w;
 auto [eig,S]=k.solve(ell,k.a2*sq(w));
 R E=eig-2*k.ma*w,q=w-k.wp,p=w-k.wm;
 auto f=k.cov(k.root(k.rp,-k.d,w,E,0,false),1,w);
 auto g=k.cov(k.root(k.rm,k.d,w,E,0,false),1,w);
 Z U=det(f,star(g))/(2*I),X=bar(det(g,f)/(2*I));
 require((n2(U)-n2(X)-p*q).contains_zero(),"inner current");
 auto e=k.exterior(w,E,r),o=k.infinity(w,E,r);
 Z D=det(e,o),N=-det(star(e),o)*cis(2*k.phase(1,r,w));
 R d=positive(lower(abs(D))),eta=k.jost_error(ell,w,w,r);
 R rb=sqrt(1+4*w*abs(q)*sq(1+eta)/sq(d));
 R err=4*w*abs(q)*eta*sq(1+eta)/(sq(d)*positive(1-eta*(1+rb)));
 Z rho=inflate(N/D,upper(err));
 R x=k.ap*q,y=k.am*p,z=ex(-x),j=q*(1-n2(rho));
 R sx,cx,sy,cy;
 arb_sinh_cosh(sx.v,cx.v,x.v,precision);
 arb_sinh_cosh(sy.v,cy.v,y.v,precision);
 R T=cx*cy-sx*sy*(n2(U)+n2(X))/(p*q);
 R dir=2*(n2(X+z*rho*U)/(q*(1-sq(z)))-p/(ex(2*y)-1));
 R pref=(j/sq(q))*(q/sx)*(p/sy);
 R fact=pref*(z*cy-T);
 R wrong=pref*(z*cy+T);
 require((dir-fact).contains_zero() && dir.finite() && fact.finite(),"factor mismatch");
 require(j>0 && (dir-wrong).disjoint_from_zero(),"insufficient precision or sign test");
 std::cout<<spin<<" "<<ell<<" "<<mm<<" "<<w100;
 for(auto v:{p,q,j,dir,fact,wrong})std::cout<<" "<<v.canonical(40);
 std::cout<<std::endl;
}
int main(int argc,char** argv){
 try{
   int bits;
   require(argc==2,"job");std::istringstream input(argv[1]);
   require(bool(input>>spin>>bits)&&(bits==384||bits==512),"input");
   Precision work(bits);
   probe(1,1,25);probe(1,1,50);probe(1,1,83);probe(1,-1,18);
   if(spin!="0.99"){probe(6,6,180);probe(6,6,230);}
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
