// Independent numerical experiment, no interval or roundoff guarantee.
// Two-double arithmetic. Inward Jost shooting, Legendre Jacobi matrices,
// Gauss integration in sqrt(omega) with no use of stored integrands.
#include <flint/flint.h>
#include <cmath>
#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <string>
struct R {
 double x,y;
 R(double a=0, double b=0):x(a),y(b){}
};
R pack(double a,double b){double s=a+b;return R(s,b-(s-a));}
R operator+(R a,R b){
 double s=a.x+b.x,d=s-a.x;
 return pack(s,((a.x-(s-d))+(b.x-d))+(a.y+b.y));
}
R operator-(R a){return {-a.x,-a.y};}
R operator-(R a,R b){return a+(-b);}
R operator*(R a,R b){
 double s=a.x*b.x;
 return pack(s,std::fma(a.x,b.x,-s)+a.x*b.y+b.x*a.y);
}
R operator/(R a,R b){
 R u=a.x/b.x;
 R v=(a-u*b).x/b.x;
 return u+(v+R(((a-u*b)-v*b).x/b.x));
}
R sq(R a){return a*a;}
R root(R a){R s=std::sqrt(a.x);return (s+a/s)*.5;}
R series(R x,bool sine=false,bool cosine=false){
 R y=1;
 for(int k=44;k>=1;k--){
   if(sine||cosine)y=1-sq(x)*y/(2*k*(2*k+(sine?1:-1)));
   else y=1+x*y/k;
 }
 return sine?y*x:y;
}
R expm(R x){
 int j=0;
 while(std::abs(x.x)>.5){x=x*.5;j++;}
 R y=series(x);
 while(j--)y=y*y;
 return y;
}
const R pi(3.141592653589793,1.2246467991473532e-16), log3(1.0986122886681098,-9.07129723500153e-17);
struct Z {
 R re,im;
 Z(R a=0,R b=0):re(a),im(b){}
};
Z operator+(Z a,Z b){return {a.re+b.re,a.im+b.im};}
Z operator-(Z a,Z b){return {a.re-b.re,a.im-b.im};}
Z operator*(Z a,Z b){return {a.re*b.re-a.im*b.im,a.im*b.re+a.re*b.im};}
Z operator*(Z a,R b){return {a.re*b,a.im*b};}
Z operator*(R a,Z b){return b*a;}
Z cj(Z a){return {a.re,-a.im};}
R n2(Z a){return sq(a.re)+sq(a.im);}
Z operator/(Z a,Z b){return (a*cj(b))*(1/n2(b));}
Z phase(R x){return {series(x,false,true),series(x,true)};}
struct Vec{Z y,p;};
Z wedge(Vec a,Vec b){return a.y*b.p-b.y*a.p;}
Vec bar(Vec a){return {cj(a.y),cj(a.p)};}
constexpr int top=33;
R angular(int l,R C,R& e){
 int idx=l/2;
 R diag[top],off[top],coeff[top];
 auto alpha=[](int j){return R(j)/root(4*j*j-1);};
 for(int i=0;i<top;i++){
   int j=2*i+(l%2);
   R a=j?alpha(j):R(0),b=alpha(j+1);
   diag[i]=j*(j+1)+C*(1-a*a-b*b);
   off[i]=C*b*alpha(j+2);
 }
 R lo=l*(l+1),hi=lo+C;
 for(int k=0;k<102;k++){
   e=(lo+hi)*.5;
   R p=diag[0]-e;
   int neg=p.x<0;
   for(int i=1;i<top;i++){
     if(p.x==0)p=1e-80;
     p=diag[i]-e-sq(off[i-1])/p;
     neg+=(p.x<0);
   }
   if(neg>idx)hi=e;else lo=e;
 }
 // Construct a null vector by solve from both ends.
 int j0=idx;
 coeff[j0]=1;
 for(int i=0;i<j0;i++)coeff[i]=off[i]/(diag[i]-e-(i?off[i-1]*coeff[i-1]:R(0)));
 for(int i=top-1;i>j0;i--)coeff[i]=off[i-1]/(diag[i]-e-(i+1<top?off[i]*coeff[i+1]:R(0)));
 for(int i=j0-1;i>=0;i--)coeff[i]=coeff[i]*coeff[i+1];
 for(int i=j0+1;i<top;i++)coeff[i]=coeff[i]*coeff[i-1];
 R v=0,w=0;
 for(int i=0;i<top;i++){
   v=v+root(2*i+(l%2)+.5)*coeff[i]; w=w+sq(coeff[i]);
 }
 return v*v/w;
}
// Stripped minus solution regular at horizon q. Return (y, Delta*y'-i*w*A*y).
Vec frobenius(R q,R v,R w,R e,R a2){
 Z b(0,-w),prev(1/root(2*q)),prev2,sum=prev,ds;
 for(int k=1;k<=220;k++){
    Z den=k*(Z(2*k*(q-1))+b*(4*q));
    Z t=((Z(k*(k-1)-e)+b*(2*q*(2*k-1)))*prev+b*(2*v*(k-1))*prev2)*(-v)/den;
    sum=sum+t;ds=ds+t*k;prev2=prev;prev=t;
    if(k>55&&n2(t).x+n2(prev2).x<1e-77)break;
 }
 R x=q+v;
 return {sum,ds*(2*(q-1)+v)+b*(sq(x)+a2)*sum};
}
// Outgoing infinity data in inverse powers, evolved inward to 1+2d
Vec inward(R d,R w,R e,R a2,int l){
 Z b(0,w);
 R x=(40+l)/w;
 Z c0(1),c1,c2,y=c0,p=c0;
 for(int k=1;k<=78;k++){
   Z t=(Z(k*(k-1)-e)*c0-2*(k-1)*(Z(k-1)+b*a2)*c1*(1/x)
            +a2*((k-2)*(k-1))/sq(x)*c2)/(b*(2*k*x));
   y=y+t;p=p+t*(k+1);c2=c1;c1=c0;c0=t;
 }
 y=y*(1/x);p=p*(-1/sq(x));
 const R end=1+2*d;
 while(x.x>end.x){
   R v=-(x-1-d)*.225;
   bool final=x.x+v.x<=end.x;
   if(final)v=end-x;
   R inv=-v/(x*(x-2)+a2);
   Z t0=y,t1=p*v,t2,sy=y+t1,sp=t1;
   for(int k=2;k<155;k++){
     int m=k-1;
     Z t=(m*(Z(2*m*(x-1))+b*(2*(sq(x)+a2)))*t1
       +v*(Z(m*(m-1)-e)+b*(2*x*(2*m-1)))*t0
       +b*(2*sq(v)*(m-1))*t2)*(inv/(k*m));
     t2=t0;t0=t1;t1=t;sy=sy+t;sp=sp+t*k;
     if(k>42&&n2(t).x<1e-69*n2(sy).x)break;
   }
   x=x+v;y=sy;p=sp*(1/v);
   if(final)break;
 }
 return {y,(x*(x-2)+a2)*p+b*(sq(x)+a2)*y};
}
double maxerr;
R integrand(R a,int l,R w){
 R a2=sq(a),d=root(1-a2),e;
 R pole=angular(l,a2*sq(w),e);
 Vec f=frobenius(1+d,-d,w,e,a2),g=frobenius(1-d,d,w,e,a2);
 Z A=wedge(f,bar(g))/Z(0,2*w),B=wedge(g,f)/Z(0,2*w);
 maxerr=std::fmax(maxerr,std::abs((n2(A)-n2(B)-1).x));
 Z rho;
 R m=1/d-1;
 if(w.x<2.8){
   Vec out=inward(d,w,e,a2,l),ev=frobenius(1+d,d,w,e,a2);
   rho=phase(2*w*(2*d-m*log3))*wedge(out,bar(ev))/wedge(ev,out);
   assert(n2(rho).x<1.00000001);
 }
 R z=expm(-2*pi*(m+2)*w),h=expm(-2*pi*m*w);
 return (1-d)/(pi*sq(d))*pole*2*w*(n2(cj(B)+z*rho*A)/(1-z*z)-h*h/(1-h*h));
}
void gauss(int n,R *x,R *weight){
 for(int i=0;i<n;i++){
   R t=std::cos(pi.x*(i+.75)/(n+.5)),der;
   for(int k=0;k<8;k++){
     R v=1,p=t;
     for(int j=2;j<=n;j++){
       R q=((2*j-1)*t*p-(j-1)*v)/j;
       v=p;p=q;
     }
     der=n*(v-t*p)/(1-t*t);t=t-p/der;
   }
   x[i]=t;weight[i]=2/((1-t*t)*sq(der));
 }
}
R calculate(R spin,int n,int last,bool trace){
 R x[64],w[64];gauss(n,x,w);
 R sum=0;
 std::ifstream data("panels.txt");
 double edges[]={0,.0125,.025,.05,.1,.2,.3,.4,.5,.65,.8,1,1.25,1.5,1.9,2.3,2.8,3.5,4.5,6,8,10};
 for(int l=0;l<=last;l++){
   R q=0;
   for(int j=1;j<int(sizeof(edges)/sizeof(edges[0]));j++){
     R low=root(edges[j-1]+1e-100),high=root(edges[j]),len=(high-low)*.5;
     for(int i=0;i<n;i++){
       R v=low+len*(x[i]+1);
       q=q+2*v*w[i]*len*integrand(spin,l,v*v);
     }
   }
   sum=sum+q;
   int label; double a,b;data>>label>>a>>b;assert(label==l);
   if(trace)printf("ell=%d integral=%.17g  diff_from_panel_mid=%.4g\n",l,q.x,(q-(a+b)*.5e-32).x);
   fflush(stdout);
 }
 printf("order=%d last=%d sum=%.17g current_error=%.6g\n",n,last,sum.x,maxerr);fflush(stdout);
 return sum;
}
int main(){
 flint_set_num_threads(1);
 printf("FLINT %s\n",FLINT_VERSION);
 R c=R(8619698595247867.)/R(1e16);
 R low=calculate(c,22,16,false),hi=calculate(c,32,16,true);
 R cal=calculate(R(9)/10,26,16,false);
 printf("reference_090=%.17g\n",cal.x);fflush(stdout);
 assert(cal.x<-.000195634794739046 && cal.x>-.000195634794739129);
 R innerL=calculate(c-R(1867)/R(1e16),24,16,false);
 R innerR=calculate(c+R(1633)/R(1e16),24,16,false);
 assert(innerL.x>0 && innerR.x<0);
 R a=calculate(c-1e-6,20,12,false),b=calculate(c+1e-6,20,12,false);
 R slope=(b-a)/2e-6;
 printf("center_change=%.6g  symmetric_slope=%.14g root_offset=%.6g\n",(hi-low).x,slope.x,(-hi/slope).x);
 fflush(stdout);
 assert(std::abs(hi.x)<9e-19&&std::abs((hi-low).x)<1e-19&&std::abs(slope.x+.00734)<.00002&&maxerr<1e-10);
}
