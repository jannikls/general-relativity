#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <stdexcept>
using std::string;
static slong P;
static string mutation;
static void check(bool b,const char* why){if(!b)throw std::runtime_error(why);}
struct B{
 arb_t a;
 B(long x=0){arb_init(a);arb_set_si(a,x);}
 B(const B&x){arb_init(a);arb_set(a,x.a);}
 B&operator=(const B&x){arb_set(a,x.a);return *this;}
 ~B(){arb_clear(a);}
};
static B dec(const char*s){B z;check(!arb_set_str(z.a,s,P),"parse");return z;}
#define BINOP(sym,op) static B operator sym(const B&x,const B&y){B z;op(z.a,x.a,y.a,P);return z;}
BINOP(+,arb_add) BINOP(-,arb_sub) BINOP(*,arb_mul) BINOP(/,arb_div)
static B sq(const B&x){B z;arb_sqr(z.a,x.a,P);return z;}
static B root(const B&x,int n=2){B z;arb_root_ui(z.a,x.a,n,P);return z;}
static B expb(const B&x){B z;arb_exp(z.a,x.a,P);return z;}
static B logb(const B&x){B z;arb_log(z.a,x.a,P);return z;}
static B hull(const B&x,const B&y){B z;arb_union(z.a,x.a,y.a,P);return z;}
static bool pos(const B&x){return arb_is_positive(x.a);}
static bool neg(const B&x){return arb_is_negative(x.a);}
static void out(string name,const B&x,int bits=92){
 check(arb_is_finite(x.a)&&arb_rel_accuracy_bits(x.a)>=bits,"accuracy");
 fmpz_t l,h,e;fmpz_init(l);fmpz_init(h);fmpz_init(e);
 arb_get_interval_fmpz_2exp(l,h,e,x.a);
 char *s=arb_get_str(x.a,43,0);
 std::printf("%s\t",name.c_str());fmpz_print(l);printf("\t");fmpz_print(h);printf("\t");fmpz_print(e);
 std::printf("\t%s\n",s);
 flint_free(s);fmpz_clear(l);fmpz_clear(h);fmpz_clear(e);
}
// For x=log(r/r0), u=b/r^2, v=b'/r, z=-b''. Enforce z>0.
struct State{B u,v;};
constexpr int N=52;
struct Jet{std::array<B,N+1> u,v,z;};
static Jet jet(const State&y){
 Jet t;t.u[0]=y.u;t.v[0]=y.v;
 t.z[0]=root(24-4*(sq(y.u)+sq(y.v)));
 check(pos(t.z[0]),"branch");
 for(int n=1;n<=N;n++){
   t.u[n]=(t.v[n-1]-2*t.u[n-1])/n;
   t.v[n]=(0-t.z[n-1]-t.v[n-1])/n;
   if(n==N)break;
   B d;
   for(int j=0;j<=n;j++){
     d=d+4*(t.u[j]*t.u[n-j]+t.v[j]*t.v[n-j]);
     if(j!=0 && j!=n)d=d+t.z[j]*t.z[n-j];
   }
   t.z[n]=(0-d)/(2*t.z[0]);
 }
 return t;
}
static State step(const State&y,const B&h){
 check(pos(h)&&!pos(h-B(1)/256)&&arb_le(h.a,(B(1)/256).a),"step size");
 State box=y;
 arb_add_error_2exp_si(box.u.a,-5);arb_add_error_2exp_si(box.v.a,-5);
 Jet rem=jet(box),t=jet(y);
 for(B d:{rem.u[1],rem.v[1]})check(pos(8+d)&&pos(8-d),"tube");
 check(pos(box.u)&&neg(rem.u[1]+rem.v[1]),"monotone event");
 State a{rem.u[N],rem.v[N]};
 for(int i=N-1;i>=0;i--){a.u=t.u[i]+h*a.u;a.v=t.v[i]+h*a.v;}
 return a;
}
static void ceiling(){
 State y{1,2};
 for(int i=1;i<=135;i++){
   y=step(y,B(1)/256);check(pos(y.u+y.v),"early crossing");
   if(i%15==0){out("u"+std::to_string(i),y.u);out("v"+std::to_string(i),y.v);}
 }
 B a=dec("0.52850859625800489560353692916926759298970127452");
 B b=dec("0.52850859625800489560353692916926759298970127453");
 if(mutation=="cross") b=a;
 State l=step(y,a-B(135)/256),r=step(y,b-B(135)/256);
 check(pos(l.u+l.v)&&neg(r.u+r.v),"event signs");
 State e=step(y,hull(a,b)-B(135)/256);
 B u=e.u, K=96/sq(u);
 out("tau",hull(a,b));out("U",u);out("Kmin",K);out("Rmin",root(K,6));
 out("Rcore_div_R",expb(0-hull(a,b)));out("Kboost",K/48);
 out("sectionalU",2*root(10)-6);out("RSch",root(48,6));
 check(pos(K-dec("361.58177731711718340061963257686335241660"))&&
       neg(K-dec("361.58177731711718340061963257686335241661")),"minimax");
}
template<class F>static B isolate(B l,B r,F f){
 check(neg(f(l))&&pos(f(r)),"bracket");
 for(int n=0;n<170;n++){
  B m=(l+r)/2,d=f(m);check(pos(d)||neg(d),"unknown sign");
  if(pos(d))r=m;else l=m;
 }
 return hull(l,r);
}
#include <flint/arb_poly.h>
struct Poly{
 arb_poly_t a;
 Poly(long n=0){arb_poly_init(a);arb_poly_set_si(a,n);}
 explicit Poly(const B&x){arb_poly_init(a);arb_poly_set_arb(a,x.a);}
 Poly(const Poly&x){arb_poly_init(a);arb_poly_set(a,x.a);}
 ~Poly(){arb_poly_clear(a);}
 Poly&operator=(const Poly&x){arb_poly_set(a,x.a);return *this;}
 B operator[](int i)const{B b;arb_poly_get_coeff_arb(b.a,a,i);return b;}
 B eval(B t)const{B b;arb_poly_evaluate(b.a,a,t.a,P);return b;}
 void set(int i,B v){arb_poly_set_coeff_arb(a,i,v.a);}
};
#define P_OP(sym,op) static Poly operator sym(const Poly&x,const Poly&y){Poly z;op(z.a,x.a,y.a,P);return z;}
P_OP(+,arb_poly_add) P_OP(-,arb_poly_sub) P_OP(*,arb_poly_mul)
static Poly operator/(const Poly&x,long n){Poly y;B b(n);arb_poly_scalar_div(y.a,x.a,b.a,P);return y;}
static Poly diff(const Poly&x){Poly z;arb_poly_derivative(z.a,x.a,P);return z;}
static B widen(B x,B e){arb_add_error(x.a,e.a);return x;}
static B ab(const B&x){B z;arb_abs(z.a,x.a);return z;}
template<class T>struct CF{
 T A,Bt,C,D,F,J,K,L;
 CF(T x):A((x+3)*(144+63*x-4*x*x)*5/3456),Bt((6-x)*(x+3)*(2*x+3)*5/3456),
 C((x+48)/384),D((216-102*x-7*x*x)/384),F((6-x)*(18-13*x)/1536),
 J(x/2+3),K(3-5*x/2),L((3*x/2-3)*(3*x/2-3)){}
};
struct FP{B h,t,q;};
static FP advance(B x,B step,FP init,bool origin,string label,int count){
 const int Nq=22;
 Poly r(x),h(init.h),t(init.t),q(init.q);
 r.set(1,step);
 CF<Poly> c(r);
 auto num=[&](){
   Poly T=3*h+c.J*t,S=2*h+c.K*t+c.L*q;
   return (c.C*t+c.D*q)*T-((4*h-2*r*t)*T-c.A*t+2*c.Bt*r*q)*S;
 };
 auto den=[&](){return 2*c.F*(3*h+c.J*t);};
 B d0=den()[0];
 B dq=c.D[0]*(3*init.h+c.J[0]*init.t)-
   (4*init.h*(3*init.h+c.J[0]*init.t)-c.A[0]*init.t)*c.L[0];
 for(int i=1;i<=Nq;i++){
   t.set(i,q[i-1]*step/i);
   h.set(i,t[i-1]*step/i);
   if(origin){
     B numer=(num()-den()*(r-Poly(x))*diff(q)*Poly(1/step))[i];
     q.set(i,numer/(i*d0-dq));
   }else{
     B numer=(Poly(step)*num()-den()*r*diff(q))[i-1];
     q.set(i,numer/(i*x*d0));
   }
 }
 t.set(Nq+1,q[Nq]*step/(Nq+1));
 h.set(Nq+1,t[Nq]*step/(Nq+1));
 h.set(Nq+2,t[Nq+1]*step/(Nq+2));
 // Scaled residual e = step*num - 2 F T r q_s
 Poly e=Poly(step)*num()-den()*r*diff(q);
 int shift=origin?Nq+1:Nq;
 for(int i=0;i<shift;i++)check(arb_contains_zero(e[i].a),"DSZ recurrence");
 Poly tail;arb_poly_shift_right(tail.a,e.a,shift);
 B I=hull(0,1),X=r.eval(I);
 CF<B> a(X);
 B H=h.eval(I),T=t.eval(I),Q=q.eval(I);
 B B0=3*H+a.J*T;
 B residual=ab(tail.eval(I)/(2*a.F*B0));
 B err;
 arb_get_abs_ubound_arf(arb_midref(err.a),residual.a,P);
 err=4*err/(origin?step*Nq:x*Nq);
 Q=widen(Q,err);T=widen(T,step*err);H=widen(H,sq(step)*err);
 B denT=3*H+a.J*T,denS=2*H+a.K*T+a.L*Q;
 B Y=(a.A*T-2*a.Bt*X*Q)/denT;
 B d=4*H-2*X*T-Y;
 B Jh=(0-(4+3*Y/denT)*denS-2*d)/(2*a.F);
 B Jt=(a.C+(2*X+(a.A-Y*a.J)/denT)*denS-a.K*d)/(2*a.F);
 B Jq=(a.D-2*a.Bt*X*denS/denT-a.L*d)/(2*a.F);
 B lip=ab(Jq)+step*(ab(Jt)+step*ab(Jh));
 B gap=(origin?B(Nq):Nq*x/step)-lip;
 if(!(pos(gap*err-residual/step)&&neg(denT)&&neg(denS)&&pos(a.F)&&pos(2*H-X*T-dec("0.08"))&&neg(T))){
  fprintf(stderr,"FP failure %s %d\n",label.c_str(),count);
  for(auto b:{X,H,T,Q,err,residual,lip,gap,denT,denS,2*H-X*T}){char*s=arb_get_str(b.a,10,0);fprintf(stderr,"%s\n",s);flint_free(s);}
  check(false,"DSZ enclosure");
 }
 if(mutation=="trace" && count==256)check(neg(2*H-X*T),"Einstein crossing");
 FP z{widen(h.eval(1),sq(step)*err),widen(t.eval(1),step*err),widen(q.eval(1),err)};
 if(count%16==0||count==2){
   string j=label+std::to_string(count);
   out(j+".h",z.h,18);out(j+".t",z.t,18);out(j+".trace",2*z.h-(x+step)*z.t,18);
 }
 return z;
}
static void validateFP(B f,B s,B pi,string name){
 B H=sq(pi)*f,T=sq(pi)*s,d=4*H-B(5)/8*T/(3*H+3*T);
 B Q=(T/8-d*(2*H+3*T))/(9*d-B(9)/16);
 out(name+"phi2",Q/sq(pi));
 B dx=B(1)/256;
 FP y{H,T,Q};
 y=advance(0,2*dx,y,true,name,2);
 for(int i=2;i<320;i++)y=advance(dx*i,dx,y,false,name,i+1);
}

static void physics(){
 B pi;arb_const_pi(pi.a,P);
 const char*a[]={"0.01174430373383958207580395197050888","0.01092685743016790420975976210022671"};
 const char*d[]={"-0.02396665200173388346850967688483727","-0.02247905518679863249031073908229466"};
 for(int i=0;i<2;i++){
   B f=dec(a[i]),s=dec(d[i]);arb_add_error(f.a,dec("5e-36").a);arb_add_error(s.a,dec("5e-36").a);
   if(mutation=="sign")s=0-s;
   B g=(0-B(1))/(16*pi*s),lam=(0-f)/(2*s);
   check(pos(g)&&pos(lam)&&pos(f),"Euclidean slope");
   string n=i?"S2.":"S1.";
   out(n+"g",g);out(n+"lambda",lam);out(n+"EH_R",4*lam);out(n+"Sunit",pi/g);
   if(mutation=="")validateFP(f,s,pi,n);
   if(mutation=="trace"){validateFP(f,s,pi,n);}
   out(n+"tadpole",2*f);out(n+"Wcancel",s/4);
 }
 out("Wald_W",64*sq(pi));
 B L=100, X=4, C=root(dec("24.9")*L-dec("27.6")),D=dec("12.3")*L-dec("13.5");
 B H=sq(sq(X))*(L-logb(X))/24;
 out("CH.C",C);out("CH.D",D);out("delayCap",H);
 check(pos(H-C),"test convention");
 B x=isolate(0,1,[&](B t){return C*sq(t)+D*t*sq(t)-1;});
 out("unitResponse",x);
 B t=isolate(0,B(1)/2,[](B w){return 8*w-5*sq(sq(w))-3;});
 B f=1-sq(sq(t)),l=B(8)/3*t*f;
 out("coexist.u",t);out("coexist.f",f);out("coexist.lambda",l);
 check(arb_contains_zero((sq(f)+l*sq(t)*t-l).a)&&pos(f-B(4)/5),"coexist");
 for(int M:{4,8,16,64,256,1024}){
  B E=M,r0=2*E,delta=B(1)/sq(r0);
  for(int gamma:{0,9}){
    B c=B(gamma)/4;
    B h=isolate(B(3)/4,1,[&](B z){return sq(z)*(z-1)+delta*(z+c);});
    B p=3-(3*sq(h)+delta)/h,q=(0-c)*delta/sq(h);
    B T=(1-p)/(4*pi*r0*h);
    B Sp=2*pi*r0*h*E, derivative=2*pi*r0*h*(2-p+q)/(1-p);
    string tag=string(gamma?"BR.":"FL.")+std::to_string(M)+".";
    check(pos(p)&&neg(p-1)&&pos(T)&&pos(p-q),"outer");
    if(mutation=="law")derivative=1/T;
    check(neg(T*derivative-1),"first law deficit");
    out(tag+"x",h);out(tag+"p",p);out(tag+"Tnorm",8*pi*E*T);out(tag+"Sratio",Sp/(4*pi*sq(E)));
    out(tag+"law",T*derivative-1);
    if(!gamma){
      B inner=delta/h;
      check(arb_contains_zero((inner+h-1).a),"second root");
      out(tag+"innerS_over_pi",inner/delta);
      out(tag+"Sfirst_over_pi",sq(r0*h)+2*logb(r0*h));
    }
  }
  B h=hull(1-expb(0-sq(r0)/8),1);
  if(M==4)h=isolate(B(3)/4,1,[&](B z){return z-1+expb(0-sq(r0)*sq(z)*z);});
  B y=sq(r0)*sq(h)*h;
  B p=3*y*expb(0-y)/h;
  check(pos(1-p)&&pos(p)&&pos(h-B(3)/4),"Platania");
  string tag="P."+std::to_string(M)+".";
  out(tag+"x",h,30);out(tag+"Tnorm",(1-p)/h,30);out(tag+"logDeficit",logb(2*p/3),30);
 }
}
int main(int argc,char**argv){
 try{
   check(argc==2||argc==3,"args");
   P=std::atoi(argv[1]);check(P==256||P==512,"precision");
   if(argc==3)mutation=argv[2];
   flint_set_num_threads(1);
   ceiling();physics();
   flint_cleanup_master();return 0;
 }catch(const std::exception&e){fprintf(stderr,"REJECT %s\n",e.what());flint_cleanup_master();return 42;}
}
