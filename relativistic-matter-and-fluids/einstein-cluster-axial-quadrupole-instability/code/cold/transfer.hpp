// The included source supplies only Arb/Acb RAII wrappers and arithmetic.
#include "balls.hpp"
#include <flint/acb_poly.h>
#include <algorithm>
#include <utility>
static B power(const B& x,int n){B y;arb_pow_ui(y.t,x.t,n,prec);return y;}
static B dec(int n){return B(1)/power(10,n);}
static B up(const B& x){ B y;arb_get_ubound_arf(arb_midref(y.t),x.t,prec);return y;}
static B mag(const Z& x){B y;acb_abs(y.t,x.z,prec);return up(y);}
static B mx(const B& x,const B& y){return x>y?x:y;}
static Z inflate(Z x,const B& err){arb_add_error(acb_realref(x.z),err.t);arb_add_error(acb_imagref(x.z),err.t);return x;}
static Z expo(const Z& x){Z y;acb_exp(y.z,x.z,prec);return y;}
static B logB(const B& x){B y;arb_log(y.t,x.t,prec);return y;}
static Z parse(const char *a,const char *b){B u,v;check(!arb_set_str(u.t,a,prec)&&!arb_set_str(v.t,b,prec),"decimal");return {u,v};}
static void show(const char *s,const Z& z){std::printf("%s ",s);acb_printn(z.z,64,0);std::puts("");}
static void showB(const char *s,const B& b){std::printf("%s ",s);arb_printn(b.t,18,0);std::puts("");}
struct Pair{Z h,j;};
const B K=B(1331)/1536, M=K*16/25, k5=root(1-2*M/5);
// Exterior. Residual of the inverse-power series integrated on [R,infty).
Pair far_data(Z l, B r){
 const int n=215;
 Z am=0,a=1,y=1,dy=0;
 for(int i=0;i<n;++i){
   Z t=((6-i*(i+1))*a+2*M*(i*i-4)*am/r)/(2*(i+1)*l*r);
   am=a; a=t; y=y+t; dy=dy-(i+1)*t/r;
 }
 B D=mag((n*(n+1)-6)*a-2*M*(n*n-4)*am/r)/((n+1)*r)+
     mag(2*M*(n*(n+2)-3)*a)/((n+2)*r*r);
 B L=B(34)/10000;
 check(mag(l)<B(35)/10000 && l.im()>L && l.re()>0,"far region");
 B err=up(D*expBall(6/(L*r)));
 showB("tail forcing times exp <=",err);
 check(err<dec(89),"exterior tail");
 Z f=inflate(y,err/L),b=inflate((1-2*M/r)*dy,err);
 Z g=expo((0-l)*(r-5+2*M*logB((r-2*M)/(5-2*M))));
 return {f*g,(b-l*f)*g};
}
// d/dr column = (b/F, (l^2/F + 6(r-M)/r^3)y), F=1-2M/r.
// Integrate the two basis vectors separately so endpoint errors are
// propagated by the true step matrix, including oscillatory cancellation.
constexpr int NE=144;
Pair exterior(Z l){
 B r=32768;
 Pair y=far_data(l,r);
 int steps=0;
 while(r>5){
   B s=r/16; if(s>512)s=512; if(s>r-5)s=r-5;
   B d=4*s, low=r-d, H=1-2*M/low, m=B(35)/10000+3/r;
   B row=mx(up(m/H),up((sq(B(35)/10000)/H+6*(1+M/low)/sq(low))/m));
   B tail=up(expBall(d*row)/(3*power(4,NE)));
   // Expand in x=(r'-r)/(-s). Use (r'-2M)y'=r'b and
   // r'^3(r'-2M)b'=[l^2 r'^4+6(r'-M)(r'-2M)]y.
   std::array<B,5> powers={sq(sq(r)),0-4*r*r*r*s,6*sq(r*s),0-4*r*s*s*s,sq(sq(s))};
   std::array<B,5> den={powers[0]-2*M*r*r*r,powers[1]+6*M*r*r*s,powers[2]-6*M*r*s*s,powers[3]+2*M*s*s*s,powers[4]};
   std::array<Z,5> num;
   for(int i=0;i<5;i++)num[i]=powers[i]*l*l;
   num[0]=num[0]+6*(r-M)*(r-2*M);num[1]=num[1]-6*s*(2*r-3*M);num[2]=num[2]+6*s*s;
   auto column=[&](Z a0,Z b0,B norm){
     std::array<Z,NE+1> a,b;
     Z y0=a[0]=a0,y1=b[0]=b0;
     for(int n=1;n<=NE;n++){
       a[n]=s*((n-1)*a[n-1]-r*b[n-1]+(n>1?s*b[n-2]:Z(0)))/(n*(r-2*M));
       Z t;
       for(int i=0;i<=std::min(n-1,4);i++) t=t+num[i]*a[n-1-i];
       t=(0-s)*t;
       for(int i=1;i<=std::min(n-1,4);i++) t=t-(n-i)*den[i]*b[n-i];
       b[n]=t/(n*den[0]);
       y0=y0+a[n];y1=y1+b[n];
     }
     return Pair{inflate(y0,tail*norm),inflate(y1,tail*norm*m)};
   };
   Pair a=column(1,0,1),b=column(0,1,1/m);
   y={a.h*y.h+b.h*y.j,a.j*y.h+b.j*y.j};
   r=r-s;++steps; check(steps<512,"exterior range");
 }
 check(arb_equal_si(r.t,5),"reach exterior trace");
 std::printf("exterior steps=%d order=%d\n",steps,NE);
 return {(k5*y.h+5*y.j/k5)/4,y.h};
}
constexpr int N4=65;
struct Poly{
 acb_poly_t q;
 Poly(){acb_poly_init(q);}
 Poly(slong n):Poly(){acb_poly_set_si(q,n);}
 Poly(const Z& n):Poly(){acb_poly_set_coeff_acb(q,0,n.z);}
 Poly(const B& n):Poly(Z(n)){}
 Poly(const Poly& x):Poly(){acb_poly_set(q,x.q);}
 Poly(Poly&& x):Poly(){acb_poly_swap(q,x.q);}
 Poly&operator=(const Poly& b){acb_poly_set(q,b.q);return *this;}
 ~Poly(){acb_poly_clear(q);}
 Z get(int i)const{Z a;acb_poly_get_coeff_acb(a.z,q,i);return a;}
 Z at(const Z& x)const{Z a;acb_poly_evaluate(a.z,q,x.z,prec);return a;}
};
#define PBIN(op,fn) Poly operator op(const Poly& a,const Poly& b){Poly c;fn(c.q,a.q,b.q,prec);return c;}
PBIN(+,acb_poly_add)
PBIN(-,acb_poly_sub)
Poly operator*(const Poly& a,const Poly& b){Poly c;acb_poly_mullow(c.q,a.q,b.q,N4+1,prec);return c;}
Poly operator/(const Poly& a,const Poly& b){Poly c;acb_poly_div_series(c.q,a.q,b.q,N4+1,prec);return c;}
Poly rad(const Poly& a){Poly b;acb_poly_sqrt_series(b.q,a.q,N4+1,prec);return b;}
Poly primitive(const Poly& a){Poly b;acb_poly_integral(b.q,a.q,prec);acb_poly_truncate(b.q,N4+1);return b;}
Poly epoly(const Poly& a){Poly b;acb_poly_exp_series(b.q,a.q,N4+1,prec);return b;}
Poly coord(B r){Poly a(r);acb_poly_set_coeff_si(a.q,1,1);return a;}
struct Bounds{B cost,logder;};
// Box containing a complex radial disk. Integrate the exact rational
// radial derivatives outwards from its center to reduce dependency.
bool bounds(B x,B L,B radius,Z l,Bounds& o){
 if(!(4*radius<x))return false;
 Z z=inflate(Z(x),radius), e=inflate(0,radius);
 Z z4=z*z*z*z;
 Z u=K*sq(x-1)/(x*x*x)+e*K*(z-1)*(3-z)/z4;
 Z d=2*K*(x-1)/(x*x*x)+e*2*K*(3-2*z)/z4;
 Z k2=1-2*u;if(!(k2.re()>0))return false;
 Z k;acb_sqrt(k.z,k2.z,prec);
 Z w=u/k2;
 o.logder=mag(w/z);
 if(!(radius*o.logder<1))return false;
 Z p=l*l*sq(x)*expBall(0-2*L)*expo(2*e*(1-w)/z);
 Z b=d*(1+4*w)-6*w*u,c=d*(1+2*w-w*w/2)-6*w*u;
 Z g=p+w,delta=(p+b)*(p+c)+4*w*p;
 if(acb_contains_zero(g.z)||acb_contains_zero(delta.z))return false;
 Z t=2*k*(1-w)*w/g;
 Z T=1+p/4-2*d*w*(c+p*(1-w)-p*w*(p+b)/16)/delta;
 Z V=4+2*d*w*(3/g+(1-w)*(p-w)/(g*g))+2*d*t*t*(w*c+5*w*p-p*(p+b))/delta;
 Z U=0-2*d*w*t*(3*p+c+p*(p+b-2*w)/4)/delta;
 Z inv=1/(k*z);
 B row1=mag((k*(1-w)+U)*inv)+2*mag(T*inv),row2=mag((2*k+U)*inv)+mag(V*inv)/2;
 o.cost=mx(up(row1),up(row2));
 return arb_is_finite(o.cost.t);
}
struct Mat {Poly a,b,c,d;};
Mat matrix(B x,B &L,B step,Z lambda,B logerr){
 Poly z=coord(x);
 Poly u=Poly(K)*(z-1)*(z-1)/(z*z*z),d=Poly(2*K)*(z-1)/(z*z*z);
 Poly k=rad(1-2*u),w=u/(1-2*u);
 Poly loga=Poly(L)+primitive(w/z);
 L=loga.at(step).re();arb_add_error(L.t,logerr.t);
 Poly p=Poly(lambda*lambda)*z*z*epoly(0-2*loga);
 Poly b=d*(1+4*w)-6*w*u,c=d*(1+2*w-w*w/2)-6*w*u;
 Poly g=p+w,iD=1/((p+b)*(p+c)+4*w*p);
 Poly t=2*k*(1-w)*w/g;
 Poly T=1+p/4-2*d*w*(c+p*(1-w)-p*w*(p+b)/16)*iD;
 Poly V=4+2*d*w*(3/g+(1-w)*(p-w)/(g*g))+2*d*t*t*(w*c+5*w*p-p*(p+b))*iD;
 Poly U=0-2*d*w*t*(3*p+c+p*(p+b-2*w)/4)*iD;
 Poly inv=1/(z*k);
 return {(k*(1-w)+U)*inv,T*inv,V*inv,(0-2*k-U)*inv};
}
// Taylor coefficients y[n] = [z^(n-1)] A y / n.
Pair advance(Pair y,const Mat& A,B step,B err){
 Poly f(y.h),g(y.j);
 for(int n=1;n<=N4;++n){
   auto line=[&](const Poly& a,const Poly& b, Z& v){
     check(a.q->length>=n&&b.q->length>=n&&f.q->length==n&&g.q->length==n,"dot dimensions");
     acb_dot(v.z,nullptr,0,a.q->coeffs,1,f.q->coeffs+n-1,-1,n,prec);
     acb_dot(v.z,v.z,0,b.q->coeffs,1,g.q->coeffs+n-1,-1,n,prec);
     acb_div_ui(v.z,v.z,n,prec);
   };
   Z i,j;
   line(A.a,A.b,i);line(A.c,A.d,j);
   acb_poly_set_coeff_acb(f.q,n,i.z);acb_poly_set_coeff_acb(g.q,n,j.z);
 }
 return {inflate(f.at(step),err),inflate(g.at(step),2*err)};
}
Pair core(Z lambda,B L){
 Z p=lambda*lambda*expBall(0-2*L),t=1;
 check(mag(p)<dec(4),"core ratio");
 Z h=1,j=1;
 for(int n=1;n<=18;n++){
   t=t*p/(2*n*(2*n+5));
   j=j+t;h=h+t*(4+2*n)/4;
 }
 return {inflate(h,dec(72)),inflate(j,dec(72))};
}
const B R=dec(6);
Z shoot(Z l){
 Pair y=exterior(l);
 show("exterior h",y.h);show("exterior j",y.j);
 B x=5,L=logB(k5),sum=0,s=B(1)/16;
 int steps=0;
 Z disk=inflate(l,R);
 const B qtail=up(1/(7*power(8,N4)));
 while(x>1){
   if(s>x-1)s=x-1;
   Bounds a,b;
   if(!bounds(x,L,8*s,disk,a)||!(8*s*a.cost<10)
     ||!bounds(x,L,s,disk,b)||!(s*b.cost<B(1)/4)){
     s=s/2; check(s>dec(15),"radial subdivision");continue;
   }
   sum=up(sum+s*b.cost);
   B norm=mx(mag(y.h),up(mag(y.j)/2));
   B err=up(norm*expBall(8*s*a.cost)*qtail);
   Mat A=matrix(x,L,0-s,l,up(8*s*a.logder*qtail));
   y=advance(y,A,0-s,err);
   x=x-s; ++steps;
   check(steps<4000&&arb_is_finite(L.t)&&acb_is_finite(y.h.z)&&acb_is_finite(y.j.z),"matter finite");
   s=2*s;
 }
 check(arb_equal_si(x.t,1),"reach center trace");
 std::printf("shell steps=%d order=%d\n",steps,N4);
 showB("log norm <=",sum);showB("alpha1",expBall(L));show("inner h",y.h);show("inner j",y.j);
 check(sum<11 && expBall(L)>B(7)/10,"uniform shell norm");
 Pair c=core(l,L);
 Z F=l*l*(c.h*y.j-c.j*y.h);show("det",F);
 return F;
}
const B M0=5000000;
B remainder(B r){check(r<R,"Cauchy radius");return up(M0*sq(r/R)/(1-r/R));}
int winding(Z v,Z slope,B delta,B radius,int shift){
 // Box centered at shift*radius, half-side radius, relative to lambda_0.
 B size=(2+shift)*radius;
 B error=up(remainder(size)+size*remainder(delta)/delta);
 auto image=[&](Z w){return inflate(v+slope*w,error)/slope/radius;};
 std::array<Z,5> corners={Z(-1,-1),Z(1,-1),Z(1,1),Z(-1,1),Z(-1,-1)};
 int n=0,plus=0,minus=0,cells=0;
 for(int k=0;k<4;k++){
   auto pt=[&](B t){return radius*(shift+corners[k]+t*(corners[k+1]-corners[k]));};
   for(int j=0;j<3;j++){
     B lo=B(j)/3,hi=B(j+1)/3;
     Z a=image(pt(lo)),b=image(pt(hi)),tube=image(pt(span(lo,hi)));
     if(tube.im()>0 || tube.im()<0 || tube.re()<0){++cells;continue;}
     check(tube.re()>0,"zero-free contour");
     auto sign=[](B t){check(t>0||t<0,"vertex off ray");return t>0?1:-1;};
     int d=(sign(b.im())-sign(a.im()))/2;
     plus+=d>0; minus+=d<0; n+=d; ++cells;
   }
 }
 showB("square half-side",radius);showB("absolute affine remainder <=",error);
 std::printf("shift=%d arcs=%d positive=%d negative=%d winding=%d\n",shift,cells,plus,minus,n);
 return n;
}
