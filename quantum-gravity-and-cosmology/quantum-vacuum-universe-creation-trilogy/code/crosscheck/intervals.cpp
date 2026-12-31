// Ball arithmetic for the scalar implications. All branch tests must be strict.
#include <flint/arb.h>
#include <flint/flint.h>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <string>
static slong prec;
struct R{
 arb_t x;
 R(long n=0){arb_init(x);arb_set_si(x,n);}
 R(const R& b){arb_init(x);arb_set(x,b.x);}
 R& operator=(const R& b){arb_set(x,b.x);return *this;}
 ~R(){arb_clear(x);}
 void show(const char* label,int digits=26)const{
   printf("%s ",label);arb_printn(x,digits,ARB_STR_MORE);puts("");
 }
};
R dec(std::string s){R a;assert(!arb_set_str(a.x,s.c_str(),prec));return a;}
#define BINARY(op,fn) R operator op(const R& a,const R& b){R t;fn(t.x,a.x,b.x,prec);return t;}
BINARY(+,arb_add)
BINARY(-,arb_sub)
BINARY(*,arb_mul)
BINARY(/,arb_div)
#define UNARY(name,fn) R name(const R& a){R t;fn(t.x,a.x,prec);return t;}
UNARY(rt,arb_sqrt)
UNARY(ln,arb_log)
UNARY(expb,arb_exp)
UNARY(th,arb_tanh)
UNARY(ath,arb_atanh)
UNARY(sh,arb_sinh)
UNARY(ch,arb_cosh)
R absb(R a){arb_abs(a.x,a.x);return a;}
R operator-(R a){arb_neg(a.x,a.x);return a;}
bool operator<(const R&a,const R&b){return arb_lt(a.x,b.x);}
bool operator>(const R&a,const R&b){return b<a;}
R hull(R a,R b){R z;arb_union(z.x,a.x,b.x,prec);return z;}
R pad(R a,R e){arb_add_error(a.x,e.x);return a;}
R sq(R a){return a*a;}
R pw(R a,unsigned n){R t;arb_pow_ui(t.x,a.x,n,prec);return t;}
R pi(){R a;arb_const_pi(a.x,prec);return a;}
void check1(){
 R x=R(1)/256;
 R gain=R(8)/32+74*16*R(10)/3*sq(x);
 assert(gain<R(1)/2 && R(4)/32+12*8*R(10)/3*sq(x)<R(1)/2);
 gain.show("bootstrap derivative");
 R loss=181*expb(-40), jet=2*dec(".288")*expb(-R(25)/3)/9-loss;
 assert(jet>dec(".00001"));
 R tail=jet*expb(-70)/300;
 assert(tail>dec("1e-38"));tail.show("missing quartic lower bound");
 R h=rt(R(20)/81)*(1-R(1)/162);
 assert(3*h>dec("1.44"));(3*h).show("3H lower bound");
 R late=rt(R(101)/3)*expb(-60);
 assert(1-late+(R(6)/7-late)/(8*101*101)>dec("1.00001"));
 R gap=rt(R(3)/2)*ln(80)-rt(3)*pi()/2-rt(2*pi());
 gap.show("plateau gap even with joint cutoff");
 assert(gap>0&&R(3)/8*rt(R(3)/2)*ln(10)>1);
 for(R B:{dec(".001"),dec(".3"),R(1),R(1000)}){
   R L=rt(3/(R(3)/4+2*sq(B)));
   assert(B*L<rt(R(3)/2));
   L.show("L_B");
 }
}
void check2(){
 R a=R(1)/2,b=R(3)/4;
 for(int i=0;i<164;i++){
   R m=(a+b)/2,s=4*m-3*th(8*m/3);
   if(s>0)b=m;else{assert(s<0);a=m;}
 }
 R floor=sq(hull(a,b))/(4*pi());
 floor.show("optimal uniform floor",40);
 assert(floor>dec(".04103872678484903347")&&floor<dec(".04103872678484903348"));
 R coef=(R(3)/2-2/(R(8)/3))/(8*pi()*(R(8)/9));
 assert(absb(coef-27/(256*pi()))<dec("1e-55"));
 coef.show("species coefficient before division by C_star");
 rt(1/coef).show("length multiplier divided by sqrt(C_star)");
 // Expand (1-u+u*s^6)^(-1/2) with u=2^-24. Integrate with s/2.
 R J=0,u=1/pw(2,24),term=R(1)/4;
 for(int k=0;k<8;k++){
   J=J+term;term=term*u*(2*k+1)*3/(2*(3*k+4));
 }
 J=pad(J,term/(1-u));J.show("homogeneous cut",36);
 assert(J>dec(".25000000558793566180")&&J<dec(".25000000558793566181"));
}
R x[6],y[6];
// Compute the derivative by Horner differentiation of each cardinal product,
// about the center. Work in units of 10^-12 in spin. Carry a separate remainder.
void spin(){
 std::ifstream in("nodes.txt");
 for(int i=0;i<6;i++){
   std::string t,l,h;int n;in>>t>>l>>h>>n;assert(in.good());
   x[i]=dec(t);
   y[i]=hull(dec(l),dec(h))*dec("1e-32");
   y[i].show("F node");
 }
 assert(y[0]>0&&y[1]>0&&y[3]<0&&y[4]<0);
 R scale=dec("1e-12"),m=dec("-.007344"),D=dec("2.1e39");
 R z[5],bary[5];
 for(int i=0;i<5;i++)z[i]=(x[i]-x[2])/scale;
 for(int i=0;i<5;i++){
   bary[i]=y[i]/scale-m*z[i];
   for(int j=0;j<5;j++)if(i!=j)bary[i]=bary[i]/(z[i]-z[j]);
 }
 for(int branch=0;branch<4;branch++){
   bool sign=branch>1;
   R lo=branch==2?dec(".861969859496"):branch==3?x[4]:x[branch];
   R hi=branch==2?x[0]:branch==3?dec(".861969859554"):x[4-branch];
   R df,dt;
   int n=512;
   for(int k=0;k<n;k++){
     R a=lo+(hi-lo)*hull(R(k)/n,R(k+1)/n),p=(a-x[2])/scale;
     R v=m*p,dv=m,w=1,e=0;
     for(int i=0;i<5;i++){
       R t=1,der=0;
       for(int j=0;j<5;j++)if(i!=j){
         der=der*(p-z[j])+t;
         t=t*(p-z[j]);
       }
       v=v+t*bary[i];dv=dv+der*bary[i];e=e+absb(t);w=w*(p-z[i]);
     }
     R f=pad(v*scale,D*pw(scale,5)*absb(w));
     if(sign){assert(branch==2?f>0:f<0);continue;}
     R slope=pad(dv,D*pw(scale,4)*e);
     R d=rt(1-sq(a)),g=sq(d/(1-d))/(16*pi());
     R physical=g*(slope-2*a*f/(sq(d)*(1-d)));
     assert(slope<0&&physical<0);
     df=k?hull(df,slope):slope;dt=k?hull(dt,physical):physical;
   }
   if(!sign){
     df.show("Fprime");dt.show("Tprime");
     R zero=x[2]-y[2]/df;
     zero.show("root MVT");
     assert(zero>dec(".8619698595247865")&&zero<dec(".8619698595247875"));
     if(branch==1)assert(zero>dec(".861969859524786588")&&zero<dec(".861969859524786802"));
   }
 }
 puts("PASS 1024 derivative and 1024 exterior sign boxes");
}
// Independent sum of derivative majorants, using analytic ratios after cutoff.
void majorant(){
 R low=0,mid=0,uv=0;
 for(int j=0;j<=45;j++){
   R n=R(j)+R(1)/2,b=j<3?dec("1.2"):dec(".441")*n,h=rt(sq(n)+sq(b)+3);
   R C=dec("1.42")+dec("1.75")*h;
   R K=dec("1.05")*(125+4*h)*(3+dec("4.6")*h*C)*(4+dec("1.5")*C);
   R S=j<3?R(j?8000:40000):110*pw(n,5)*expb(-3*n);
   R B=j<3?R(55):55+4*n;
   assert(dec("1e19")*pw(h,7)<S*expb(B));
   R v=b*S*expb(5)*pw(dec(".26")*B*K,5);
   if(j==45)v=v/(1-pw(1+1/n,31)*expb(-3));
   if(j<3)low=low+v;else mid=mid+v;
 }
 for(int i=0;i<=20;i++){
   R x=dec("2.2")+i,K=5000*sq(dec("2.9")*x),B=50+11*x;
   R v=3*x*dec("1e5")*pw(x,3)*expb(5-7*(x-1))*pw(dec(".26")*B*K,5);
   if(i==20)v=v/(1-pw(1+1/x,19)*expb(-7));
   uv=uv+v;
 }
 (low+mid+uv).show("D5 majorant");
 assert(low+mid+uv<dec("2.1e39"));
}
void optical(){
 R beta=-y[5]*dec("1e-76"),M=dec("1e38"),N=dec("1e36"),L=2*(1-rt(dec(".19")))*M/999;
 assert(beta>dec("1.95634794739046e-80")&&beta<dec("1.95634794739129e-80"));
 R h=dec(".001"),K=4*sq(L),crit=1/(4*999*999*K*beta);
 crit.show("product A0");
 assert(crit>dec("250.98407555917")&&crit+dec("1e-68")<dec("250.98407555928"));
 assert(2*rt(K*beta*dec("250.98407"))<R(1)/999);
 assert(2*rt(K*beta*dec("117.2502"))<dec(".00068417663936"));
 assert(K*dec("1e-160")<beta && 2*ln(1+dec("1e80"))<400);
 R B=beta*dec("250.98408"),I=2*rt(K*B)-B;
 R left=I-K*dec("1.7360e-82"),right=I-K*dec("1.7356e-82");
 assert((1-h+400*B)*left+400*h*B<h&&(1-h)*right>h);
 R offset=(I-h/(1-h))/K*dec("1e82");
 offset.show("scaled turn offset lower estimate");
 R k=R(1)/250,s=rt(k),t=ath(h/s)/s,b=dec("1e-5");
 R curv=N*k/sq(L);
 t.show("compact minimum time");
 curv.show("compact N curvature");
 assert(curv<dec("3.137e-37")&&t>dec(".250020")&&b+ath(h/(s*(1-h*b)))/s<dec(".250031"));
 R kappa=91*sq(pi())/4860;
 assert(4*pi()*(kappa-dec("1e-15"))>1&&4*pi()*(kappa+dec("1e-15"))<16);
 R bound=N*(4/sq(M)+dec("2.02")*k/sq(L)),prod=dec("1e-36")*k*sq(1-b)/(N*beta);
 bound.show("local N curvature upper");prod.show("squeezed necessary product lower");
 assert(bound<dec("6.5e-37")&&prod>200000&&sq(k*(1-b))/(4*sq(L)*beta)>15000);
 assert(sq(1-h*b)-sq(h)/k>sq(dec(".9998")));
 assert(k*(R(1)/4-b)-N*beta/3>dec(".00068417663936"));
}
int main(){
 flint_set_num_threads(1);
 for(int n:{256,512}){
   prec=n;
   printf("FLINT %s %d bits\n",FLINT_VERSION,n);
   check1();check2();majorant();spin();optical();
   puts("PASS interval audit");fflush(stdout);
 }
 flint_cleanup();
}
