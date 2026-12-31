// Single-threaded FLINT/Arb. Every printed decimal is a ball, including the tail error.
// No optimizer is linked. The two integer mesh parameters are free witness choices.
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_calc.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
static slong prec;
static void check(bool b, const char* m){ if(!b){std::fprintf(stderr,"FAIL %s\n",m);std::exit(2);} }
struct A{
  arb_t x;
  A(long k=0){arb_init(x);arb_set_si(x,k);}
  A(const A& u){arb_init(x);arb_set(x,u.x);}
  ~A(){arb_clear(x);}
  A& operator=(const A& u){arb_set(x,u.x);return *this;}
  std::string str()const{check(arb_is_finite(x),"finite");char* p=arb_get_str(x,20,0);
     std::string s(p);flint_free(p);return s;}
};
#define OP(c,f) static A operator c(const A&a,const A&b){A r;arb_##f(r.x,a.x,b.x,prec);return r;}
OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
#define FN(f) static A f(const A&a){A r;arb_##f(r.x,a.x,prec);return r;}
FN(cosh) FN(sinh) FN(exp) FN(sin) FN(cos)
static A sq(const A&a){return a*a;}
static A power(const A&a,const A&b){A r;arb_pow(r.x,a.x,b.x,prec);return r;}
static bool pos(const A&a){return arb_is_positive(a.x);}
static bool meet(const A&a,const A&b){return arb_overlaps(a.x,b.x);}
static A pi(){A r;arb_const_pi(r.x,prec);return r;}
static A ab(const A&a){A r;arb_abs(r.x,a.x);return r;}
template<class F> static A root(A l,A r,F f){
  check(pos(f(l)) && pos(0-f(r)),"opposite signs");
  for(int j=0;j<prec-35;j++){
    A mid=(l+r)/2, v=f(mid);
    if(pos(v))l=mid; else if(pos(0-v))r=mid; else break;
  }
  A out;arb_union(out.x,l.x,r.x,prec);
  check(arb_rel_accuracy_bits(out.x)>prec-55,"root bits");return out;
}
static A bandwidth(int q){
  if(q==4)return 1;
  A g=A(q)/4;
  A t=root(A(1)/4,pi()/2,[&](A y){return y*cos(y)-(1-g)*sin(y);});
  return t*power(sin(t)/t,1/g);
}
struct Row{long c,q,h,r;};
static const Row grid[]={
{2,1,3000000,0},{2,2,3000000,0},{2,4,1779914,101147},
{3,1,3000000,0},{3,2,3659284,560951},{3,4,1683261,65579},
{5,1,6681494,761133},{5,2,3060035,489030},{5,4,1626903,39686},
{10,1,5087611,694935},{10,2,2812227,449686},{10,4,1594381,20996},
{20,1,4644252,667982},{20,2,2724080,432577},{20,4,1581300,11498}};
static A dual(const Row &p){
  const int m=12*p.c;
  A L=p.c*p.c,g=A(p.q)/4,h=A(p.h)/1000000/p.c,r=A(p.r)/1000000,B=1;
  std::vector<A>a(m),z(m),R(m);
  for(int j=0;j<m;j++){
    a[j]=cosh(h*(j+1-r));z[j]=L*(sq(a[j])-1);
    check(pos(z[j]-1) && (!j||pos(a[j]-a[j-1])),"ordered UV");
    B=B*(a[j]+1)/(a[j]-1);
  }
  A D0=(B+1/B)/2,loss=0;
  for(int j=0;j<m;j++){
    R[j]=(0-2*L)*sq(a[j])/z[j];
    for(int k=0;k<m;k++)if(j!=k)R[j]=R[j]*(a[k]+a[j])/(a[k]-a[j]);
    check(pos((j%2?1:-1)*R[j]),"sign");
    if(j%2==0)loss=loss-R[j]/power(z[j],g);
  }
  // Rational identity at threshold and two more points by independent complex multiplication.
  for(int y:{0,1,3}){
    A re=1,im=0,partial=D0,s=L*(1+y*y);
    for(int j=0;j<m;j++){
      A u=(sq(a[j])-y*y)/(sq(a[j])+y*y),v=2*y*a[j]/(sq(a[j])+y*y);
      A tmp=re*u-im*v;im=im*u+re*v;re=tmp;
      partial=partial+R[j]*s/(s+z[j]);
    }
    check(meet(re,partial)&&meet(sq(re)+sq(im),1),"partial fractions");
    check(arb_rel_accuracy_bits(partial.x)>prec-145,"partial precision");
  }
  A out=(1+D0-loss)/2;
  check(arb_rel_accuracy_bits(out.x)>prec-55,"dual accuracy");
  return out;
}
static A one(const Row &p){
  A L=p.c*p.c,g=A(p.q)/4;
  if(p.q==4)return sq(L+1)/(4*L);
  // Compare [L^g g^g (1-g)^(1-g)]^4 with 1 in integer arithmetic.
  long k=p.c*p.c;
  if((p.q==1 && 27*k<=256)||(p.q==2 && k<=4))return 1;
  A t=root(1,g*L/(1-g),[&](A z){return (1+g)*L+g*z-L*power(z,g);});
  return (1-1/power(t,g))*(1+L/t);
}
struct Data{int c;bool reconstruct;};
static int integrand(acb_ptr out,const acb_t t,void* raw,slong order,slong pr){
  Data p=*static_cast<Data*>(raw);
  check(order<=1,"order");
  acb_t u,v,w;acb_init(u);acb_init(v);acb_init(w);
  acb_sinh_cosh(u,v,t,pr);acb_mul_ui(w,t,2*p.c,pr);acb_sin(w,w,pr);
  acb_mul(out,u,w,pr);acb_mul(w,v,v,pr);acb_mul(u,v,w,pr);acb_div(out,out,u,pr);
  if(p.reconstruct){
    acb_mul_ui(w,w,p.c*p.c,pr);acb_add_ui(w,w,3,pr);
    acb_mul_ui(out,out,3,pr);acb_div(out,out,w,pr);
  }
  acb_clear(w);acb_clear(v);acb_clear(u);return 0;
}
static A sine_check(int c){
  A dt=pi()/(2*c),V=0,M=0,F=0,t=0;
  mag_t tol;mag_init(tol);mag_set_ui_2exp_si(tol,1,-prec+18);
  acb_t a,b,val;acb_init(a);acb_init(b);acb_init(val);
  for(int i=0;!pos(t-prec/4);i++){
    acb_set_arb(a,t.x);t=(i+1)*dt;acb_set_arb(b,t.x);
    for(int j=0;j<=1;j++){
      Data param{c,j==1};
      int ret=acb_calc_integrate(val,integrand,&param,a,b,prec-18,tol,nullptr,prec);
      check(ret==0 && acb_is_finite(val) && arb_contains_zero(acb_imagref(val)),"quadrature");
      A term;arb_set(term.x,acb_realref(val));
      if(j) F=F+term; else {M=M+term;V=V+ab(term);}
    }
  }
  mag_clear(tol);acb_clear(a);acb_clear(b);acb_clear(val);
  A tail=1/(2*sq(cosh(t)));
  for(A* p:{&V,&M,&F})arb_add_error(p->x,tail.x);
  A pref=sinh(pi()*c)/(pi()*c*c),N=(1+pref*V)/2;
  M=M*pref;F=1-pref*F;
  A x=A(3)/(c*c),theta;arb_sqrt(theta.x,x.x,prec);arb_asinh(theta.x,theta.x,prec);
  A expect=sq(sin(c*theta))/3;
  check(meet(M,1)&&meet(F,expect),"mass or reconstruction");
  check(arb_rel_accuracy_bits(M.x)>65 && arb_rel_accuracy_bits(F.x)>65,"cancellation");
  std::printf("CUT\t%d\t%s\t%s\t%s\t%s\n",c,M.str().c_str(),F.str().c_str(),
    N.str().c_str(),(N*c*c/exp(pi()*c)).str().c_str());
  return N;
}
int main(int argc,char**argv){
  check(argc==2,"pass 256 or 512");prec=std::atoi(argv[1]);check(prec==256||prec==512,"bits");
  flint_set_num_threads(1);
  std::fprintf(stderr,"FLINT %s  bits=%ld  threads=%d\n",FLINT_VERSION,(long)prec,flint_get_num_threads());
  A e=exp(A(1));check(pos(e-A(27)/10)&&pos(A(28)/10-e),"Euler number");
  A limit=1/(8*pi()*e);
  check(meet(limit,exp(A(-1))/pi()/8),"limit normalization");
  std::printf("LIMIT\t%s\n",limit.str().c_str());
  for(const Row&p:grid){
    A c=p.c,g=A(p.q)/4,b=bandwidth(p.q),H=pi()/2,lo=dual(p),floor=one(p);
    A hi=A(1)/2+sq(cosh(H*b*c))*power(H,2*g-2)/(2*pi()*g*sq(b*c));
    if(p.q==4){
      A L=sq(c);
      check(meet(floor,1+sq(L-1)/(4*L)),"unit-power floor");
      A test=sine_check(p.c);check(pos(hi-test),"upper");hi=test;
    }
    A scaled=lo*sq(c)/exp(pi()*c);
    check(meet(scaled,lo*c*c*exp(0-c*pi())),"scaled dual");
    check(pos(hi-lo)&&pos(hi-floor),"weak duality");
    if(p.r==0){check(meet(floor,1)&&pos(1-lo),"unit");hi=1;}
    else check(pos(lo-floor),"improvement");
    std::printf("ROW\t%ld\t%ld\t%s\t%s\t%s\t%s\t%s\n",p.c,p.q,
     floor.str().c_str(),lo.str().c_str(),hi.str().c_str(),b.str().c_str(),
     scaled.str().c_str());
    std::fflush(stdout);
  }
  flint_cleanup();return 0;
}
