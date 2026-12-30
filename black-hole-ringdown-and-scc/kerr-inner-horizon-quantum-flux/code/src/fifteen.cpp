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
struct Cell:Kerr{
 int l,N;
 R a,b,c,h,r,delta,eta;
 bool neg;
 Bounds bound;
 Cell(int ell,R left,R right):l(ell),a(left),b(right),c((a+b)/2),h((b-a)/2),
   r(ap*(a-wp)>24?R(0):R(30+l)/a),delta(h*17/8),eta(r<1?R(0):jost_error(l,a,b,r)),neg(c<wp),
   bound(majorants(l,c,delta,r,neg)){
  N=20;
  R target("1e-14"),factor=r<1?R(1):power(c,l);
  while(!(bound[0]*8 < power(4,N)*target &&
          bound[angles]*8 < power(4,N)*target &&
          bound[angles+1]*8*factor < power(4,N)*target &&
          bound[angles+2]*8*factor < power(4,N)*target)){
   N+=2;require(N<340,"ellipse");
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
 z.e=upper(abs(a)*ex(abs(alpha*t)));return z;
}

// t/(exp(beta t)-1), including zero.
Model bose(R beta,R c,R t){
 Model one(R(1)),w(c);w.set(1,t);
 if(abs(c)<2*abs(t) || abs(beta*c)<R(1)/2){
  Model v;
  R R0=abs(beta)*(abs(c)+abs(t)),s=beta;
  Model power_(R(1));
  for(int k=0;k<=Model::K;k++){
   v=v+Model(s)*power_;
   s=s*beta/(k+2);power_=power_*w;
  }
  v.e=upper(v.e+abs(s)*power(abs(c)+abs(t),Model::K+1)*ex(R0));
  return one/v;
 }
 if(c>0){
  auto z=thermal(beta,c,t);
  return w*z/(one-z);
 }
 return w/(thermal(beta,-c,-t)-one);
}
struct Integral:Cell{
 std::array<Model,angles+3> col;
 int leaves=0;
 R min_gap=R("1e100"),max_err=0;
 Integral(int l,R left,R right):Cell(l,left,right){
  std::vector<R> ct(4*N);
  for(int i=0;i<4*N;i++)arb_cos_pi(ct[i].v,(R(i)/(2*N)).v,precision);
  std::vector<Row> q;
  for(int i=0;i<N;i++)q.push_back(sample(l,c+h*ct[2*i+1],r,neg));
  // Discrete cosine transform at Chebyshev roots, then exact basis change in balls.
  AcbPoly prev,cur;
  acb_poly_set_coeff_si(cur.v,0,1);
  for(int k=0;k<N;k++){
   Row coef{};
   for(int i=0;i<N;i++){
    auto &v=ct[((2*i+1)*k)%(4*N)];
    for(int m=0;m<angles+3;m++)acb_addmul_arb(coef[m].v,q[i][m].v,v.v,precision);
   }
   for(int m=0;m<angles+3;m++){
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
  for(int m=0;m<angles+3;m++)col[m].e=upper(col[m].e+8*bound[m]/power(4,N));
 }

 Angular integral(R x,R t,int depth){
  require(depth<16,"frequency subdivision");
  try{
   R center=c+h*x,width=h*t;
   auto U=col[angles].restrict_to(x,t),D=col[angles+1].restrict_to(x,t);
   auto Q=col[angles+2].restrict_to(x,t)/D;
   R gap=lower(abs(D.get(0)))-D.tail(1);
   R er=0;
   if(r<1)er=ex(-ap*(a-wp))*U.tail()/(a-wp);
   else{
    R ratio=sqrt(1+4*b*(abs(c-wp)+h)*(1+eta)*(1+eta)/sq(gap));
    R k=1-eta*(1+ratio);
    if(!(k>0))throw Split{};
    er=4*b*eta*sq(1+eta)*U.tail()/(sq(gap)*k);
    if(!neg)er=er*ex(-ap*(center-width-wp));
   }
   Q.e=upper(Q.e+er);
   auto mult=bose(2*ap,neg?center-wp:wp-center,neg?width:-width);
   auto vacuum=bose(2*am,center-wm,width);
   auto value=Model(2*scale)*(mult*Q.square_norm()-vacuum);
   Angular values;
   for(int i=0;i<angles;i++){
    
    R avg=(value*col[i].restrict_to(x,t)).average();
    if(!(upper(avg)-lower(avg)<R("1e-9")))throw Split{};
    values[i]=2*width*avg;
   }
   min_gap=std::min(min_gap,lower(gap));
   max_err=std::max(max_err,upper(er));
   leaves++;
   return values;
  }catch(const Split&){
   R s=t/2;
   auto left=integral(x-s,s,depth+1);
   auto right=integral(x+s,s,depth+1);
   for(int i=0;i<angles;i++)left[i]=left[i]+right[i];
   return left;
  }
 }
 void run(int j,int id,int depth){
  auto value=integral(0,1,0);
  std::cout<<spin<<" "<<l<<" "<<az<<" "<<j<<" "<<id<<" "<<depth<<" "<<N<<" "<<leaves;
  for(auto &v:value)std::cout<<" "<<v.canonical(23);
  std::cout<<" "<<min_gap.canonical(30)<<" "<<max_err.canonical(30)<<"\n"<<std::flush;
 }
};
const int edges[]={1,2,4,8,16,32,64,125,200,300,425,575,750,950,1150,1350,1550,1750,2000,2250,2500,2750,3000,3250,3500,3750,4000,4250,4500,4750,5000};
void compute(int l,int j,R a,R b,int id,int depth){
 Kerr k;
 R c=(a+b)/2,D=(b-a)*17/16;
 bool cut=!(D*10<9*abs(Z(c-k.wp,pi()/k.ap))&&D*10<9*abs(Z(c-k.wm,pi()/k.am)));
 if(!cut){
  try{Integral(l,a,b).run(j,id,depth);return;}
  catch(const std::exception&){
   if(depth>=6)throw;
  }
 }
 require(depth<7,"dyadic budget");
 compute(l,j,a,c,2*id,depth+1);compute(l,j,c,b,2*id+1,depth+1);
}
struct Infrared:Kerr{
 static constexpr int cols=angles+4,N=64;
 using Node=std::array<Z,cols>;
 const R c=R(1)/500,h=c,delta=h*17/8;
 int l;
 R r;
 std::array<Model,cols> col;
 int leaves=0;
 R min_gap=R("1e100"),max_err=0;
 Node sample_ir(R w)const{
  auto [eig,S]=solve(l,a2*sq(w));
  R E=eig-2*ma*w,q=w-wp,p=w-wm;
  auto f=cov(root(rp,-d,w,E,0,false),1,w);
  auto g=cov(root(rm,d,w,E,0,false),1,w);
  Z U=det(f,star(g))/(2*I),X=bar(det(g,f)/(2*I));
  require((n2(U)-n2(X)-p*q).contains_zero(),"inner current");
  State e=exterior(w,E,r);
  Z num=-bar(e.y)*cis(2*phase(1,r,w));
  Node row;
  for(int i=0;i<angles;i++)row[i]=S[i];
  row[angles]=U;row[angles+1]=e.y;
  row[angles+2]=(az>0?ex(ap*q)*X*e.y+num*U:X*e.y+ex(-ap*q)*num*U)/q;
  row[angles+3]=e.d+r*D(r)/A(r)*e.y;
  return row;
 }
 std::array<R,cols> bounds()const{
  R W=c+delta,C=a2*sq(W),E=l*(l+1)+C+2*abs(ma)*W;
  solve(l,a2*sq(c),true);
  auto f=root(rp,-d,c,E,delta,true),g=root(rm,d,c,E,delta,true);
  R interior=(f.y.re()*g.d.re()+f.d.re()*g.y.re())/2;
  R x=rp+d,H=sqrt(D(x)),H1=sqrt(D(r)),n=l+R(1)/2;
  auto e=root(rp,d,c,E,delta,true);
  R lambda=n+c*A(x)/H,L=n+c*A(r)/H1;
  R init=(lambda+(x-1)/(2*H))*sqrt(H)*e.y.re()+e.d.re()/sqrt(H);
  R length=ln((r-1+H1)/(x-1+H)),t=travel(x,r);
  R ir=((x-1)/H-1)/sq(d);
  R extra=(4*abs(ma)*W*(ir+1/H)+(sq(ma)+sq(d)/4)*ir)/(2*n);
  R expcost=(n+C/(2*n))*length+extra+(delta+sq(delta)/(2*c))*t;
  R v=init*L/n*ex(expcost+delta*(t+2*abs(travel(1,x))));
  // Both phases relative to r=1 are bounded by v. Removing the phase costs one more factor.
  v=v*ex(delta*abs(travel(1,r)));
  R den=v/(L*sqrt(H1));
  std::array<R,cols> res;
  for(int i=0;i<angles;i++)res[i]=2*sq(1+E+C);
  res[angles]=interior;res[angles+1]=den;
  res[angles+2]=interior*den*(1+ex(ap*(delta+(az>0?c-wp:wp-c))))/positive(abs(abs(c-wp)-delta));
  res[angles+3]=v*sqrt(H1)+((r-1)/2+r*D(r)/A(r))*den;
  return res;
 }
 Infrared(int ell):l(ell),r(ell?55:5){
  auto bound=bounds();
  std::vector<R> ct(4*N);
  for(int i=0;i<4*N;i++)arb_cos_pi(ct[i].v,(R(i)/(2*N)).v,precision);
  std::vector<Node> q;
  for(int i=0;i<N;i++)q.push_back(sample_ir(c+h*ct[2*i+1]));
  AcbPoly prev,cur;
  acb_poly_set_coeff_si(cur.v,0,1);
  for(int k=0;k<N;k++){
   Node coef{};
   for(int i=0;i<N;i++){
    auto &v=ct[((2*i+1)*k)%(4*N)];
    for(int m=0;m<cols;m++)acb_addmul_arb(coef[m].v,q[i][m].v,v.v,precision);
   }
   for(int m=0;m<cols;m++){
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
  for(int m=0;m<cols;m++)col[m].e=upper(col[m].e+8*bound[m]/power(4,N));
 }
 Angular integral(R x,R t,int depth){
  require(depth<16,"frequency subdivision");
  try{
   R center=c+h*x,width=h*t;
   auto U=col[angles].restrict_to(x,t),D=col[angles+1].restrict_to(x,t);
   auto Q=col[angles+2].restrict_to(x,t)/D;
   auto P=D.conj()*col[angles+3].restrict_to(x,t);
   R gap=lower(P.get(0).re())-P.tail(1);
   if(!(gap>0) || (l==0 && depth<4))throw Split{};
   R er=2*U.tail()/gap;
   bool neg=az>0;
   if(!neg)er=er*ex(-ap*(center-width-wp));
   Q.e=upper(Q.e+er);
   auto mult=bose(2*ap,neg?center-wp:wp-center,neg?width:-width);
   auto vacuum=bose(2*am,center-wm,width);
   auto value=Model(2*scale)*(mult*Q.square_norm()-vacuum);
   Angular values;
   for(int i=0;i<angles;i++){
    
    R avg=(value*col[i].restrict_to(x,t)).average();

    values[i]=2*width*avg;
   }
   min_gap=std::min(min_gap,lower(gap));
   max_err=std::max(max_err,upper(er));
   leaves++;
   return values;
  }catch(const Split&){
   R s=t/2;
   auto left=integral(x-s,s,depth+1);
   auto right=integral(x+s,s,depth+1);
   for(int i=0;i<angles;i++)left[i]=left[i]+right[i];
   return left;
  }
 }
 void run(int j,int id,int depth){
  auto value=integral(0,1,0);
  std::cout<<spin<<" "<<l<<" "<<az<<" "<<j<<" "<<id<<" "<<depth<<" "<<N<<" "<<leaves;
  for(auto &v:value)std::cout<<" "<<v.canonical(23);
  std::cout<<" "<<min_gap.canonical(30)<<" "<<max_err.canonical(30)<<"\n"<<std::flush;
 }
};
int main(int argc,char** argv){
 try{
  require(argc==2,"job");
  std::istringstream s(argv[1]);int l,j,count,bits;
  require(bool(s>>spin>>l>>az>>j>>count>>bits) && spin=="0.99" && l>=0 && l<=5 && az>=-l && az<=l && ((j==-1&&count==1)||(j>=2&&j<30&&count>=1&&count<=30-j)) && (bits==384||bits==512),"input");
  Precision prec(bits);
  if(j==-1)Infrared(l).run(-1,0,0);
  else for(int k=j;k<j+count;k++)compute(l,k,R(edges[k])/1000,R(edges[k+1])/1000,0,0);
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
