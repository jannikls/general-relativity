// Independent interval integration of continuum first variation, no P1 system.
// Jets use x in [0,1] with t=t_left+h*x. Last coefficient via Taylor remainder.
#include <flint/arb.h>
#include <array>
#include <cstdio>
#include <cstdlib>
constexpr int prec=256, order=8;
struct Ball{
 arb_t b;
 Ball(long x=0){arb_init(b);arb_set_si(b,x);}
 Ball(const Ball& x){arb_init(b);arb_set(b,x.b);}
 Ball& operator=(const Ball& x){arb_set(b,x.b);return *this;}
 ~Ball(){arb_clear(b);}
};
#define OP(S,F) Ball operator S(const Ball& x,const Ball& y){Ball a; F(a.b,x.b,y.b,prec);return a;}
OP(+,arb_add) OP(-,arb_sub) OP(*,arb_mul) OP(/,arb_div)
Ball bound(Ball a,Ball b){Ball c;arb_union(c.b,a.b,b.b,prec);return c;}
void print(const char* label,Ball a){printf("%s ",label);arb_printn(a.b,30,0);puts("");}
void check(Ball a,Ball b){if(!arb_lt(a.b,b.b))std::abort();}
struct Jet{
 std::array<Ball,order+1> a;
 Jet(long x=0){a[0]=x;}
 Ball& operator[](int i){return a[i];}
};
Jet operator+(Jet a, Jet b){for(int i=0;i<=order;i++)a[i]=a[i]+b[i];return a;}
Jet operator-(Jet a, Jet b){for(int i=0;i<=order;i++)a[i]=a[i]-b[i];return a;}
Jet operator*(Jet a, Jet b){
 Jet c;
 for(int k=0;k<=order;k++)for(int i=0;i<=k;i++) c[k]=c[k]+a[i]*b[k-i];
 return c;
}
Jet operator/(Jet a, Jet b){
 Jet c;
 for(int k=0;k<=order;k++){
   for(int i=1;i<=k;i++)a[k]=a[k]-b[i]*c[k-i];
   c[k]=a[k]/b[0];
 }
 return c;
}
Jet expj(Jet a){
 Jet y;arb_exp(y[0].b,a[0].b,prec);
 for(int k=1;k<=order;k++){
   for(int i=1;i<=k;i++)y[k]=y[k]+i*a[i]*y[k-i];
   y[k]=y[k]/k;
 }
 return y;
}
using Loads=std::array<Jet,4>;
Loads terms(Ball t0,Ball h,int m){
 Jet t;t[0]=t0;t[1]=h;
 Jet z=1/(t*(2-t)),r=2*(1-t)*z*z;
 Jet f=expj(1-z),fp=f*r,fpp=f*(r*r-2*z*z-2*r*r/z);
 int l=m*(m+1);
 Jet b=f/2-fpp/l;
 Jet p=3*f*f/2+2*fp*fp/l+2*l*b*b/(l-2);
 Jet g=(l+2)*f/4+fp/2;
 return {g*expj((m+1)*t),g*expj((0-m)*t),p*expj(-3*t)/8-expj(t)*f*f/4,f*f};
}
Ball integral(Jet f){
 Ball a;for(int i=0;i<=order;i++)a=a+f[i]/(i+1);return a;
}
void solve(int m,int n){
 Ball h=Ball(1)/n, mu=m==2? Ball(4)/15:Ball(8)/35;
 Ball previous,triangle,other,charge;
 for(int k=n/256;k<2*n-n/256;k++){
   Ball t=k*h;
   auto f=terms(t,h,m), ranges=terms(bound(t,t+h),h,m);
   for(int j=0;j<4;j++) f[j][order]=ranges[j][order];
   Jet& A=f[0];Jet& B=f[1];
   Ball diagonal;
   for(int i=0;i<=order;i++)for(int j=0;j<=order;j++)
     diagonal=diagonal+B[i]*A[j]/(j+1)/(i+j+2);
   triangle=triangle+h*(integral(B)*previous+h*diagonal);
   previous=previous+h*integral(A);
   other=other+h*integral(f[2]);charge=charge+h*integral(f[3]);
 }
 // Omitted endpoints. See the paper. Width far above analytic tail bound.
 Ball pad=bound(-1,1);
 for(int i=0;i<36;i++)pad=pad/10;
 Ball j=m*mu*(charge+pad)/2;
 Ball dm=2*mu*(triangle*2/(2*m+1)+other+pad);
 Ball slope=8*dm/(j*j);
 printf("m=%d panels per unit=%d order=%d prec=%d\n",m,n,order,prec);
 print("j",j);print("d",dm);print("Q/eps limit",slope);
 // Finite-epsilon comparison constants derived in the paper, independent of jet precision.
 Ball e=Ball(1)/1000000000000000L;
 Ball Dhat=1+bound(-1,1)*230000000*e*e;
 Ball d=dm+bound(-1,1)*5000000000L*e;
 Ball quotient=4*Dhat*(2*d+e*d*d+bound(-1,1)*230000000*e)/(j*j);
 print("Q(1e-15)/eps",quotient);print("Q(1e-15)",quotient*e);
 check(Ball(1)/4,j);check(j,Ball(7)/20);check(0,d);check(d,1);
 check(Ball(m==2?52635:50205)/1000,quotient);
 check(quotient,Ball(m==2?52645:50215)/1000);
}
int main(){
 for(int m:{2,3})for(int n:{512,1024})solve(m,n);
 flint_cleanup();
}
