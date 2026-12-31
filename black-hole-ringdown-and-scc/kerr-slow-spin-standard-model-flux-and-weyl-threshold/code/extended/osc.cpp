// Independent normalized Wronskian calculation. No project includes.
// Use B at spin -j/2, but accumulate the Euler derivative of the slow
// *factor*, put back its power in the determinant and use a real prefactor.
#include <flint/acb.h>
#include <flint/arb_hypgeom.h>
#include <atomic>
#include <thread>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <utility>
using namespace std;
static long bits;
static void demand(bool yes){if(!yes){fputs("oscillator check failed\n",stderr);exit(3);}}
struct RealBall{
 arb_t r;
 RealBall(long m=0){arb_init(r);arb_set_si(r,m);}
 RealBall(const RealBall& x){arb_init(r);arb_set(r,x.r);}
 ~RealBall(){arb_clear(r);}
 RealBall& operator=(const RealBall& x){arb_set(r,x.r);return *this;}
 void show() const{demand(arb_is_finite(r));arb_printn(r,57,0);}
};
using R=RealBall;
R operator*(const R&a,const R&b){R c;arb_mul(c.r,a.r,b.r,bits);return c;}
R operator/(const R&a,const R&b){R c;arb_div(c.r,a.r,b.r,bits);return c;}
R operator+(const R&a,const R&b){R c;arb_add(c.r,a.r,b.r,bits);return c;}
R operator-(const R&a,const R&b){R c;arb_sub(c.r,a.r,b.r,bits);return c;}
R root(const R& x){R c;arb_sqrt(c.r,x.r,bits);return c;}
R exponential(const R& x){R c;arb_exp(c.r,x.r,bits);return c;}
R circle;
struct ComplexBall{
 acb_t z;
 ComplexBall(long i=0){acb_init(z);acb_set_si(z,i);}
 ComplexBall(const ComplexBall&)=delete;
 ~ComplexBall(){acb_clear(z);}
 R modulus() const{R t;acb_abs(t.r,z,bits);return t;}
 void inflate(const R& x){acb_add_error_arb(z,x.r);}
};
using C=ComplexBall;
R mode(int j,const R& t,const R& beta){
 // On z = radius * exp(i pi/4). Use a uniform matching circle.
 const int radius=22,N=radius*radius,J=3*N+120,M=-j-1;
 R half=R(j)/2, a=beta*radius/root(2);
 C shift,lambda;
 acb_set_arb_arb(shift.z,half.r,t.r);
 acb_set_arb_arb(lambda.z,a.r,a.r);
 C f(1),older,F(1),DF,divisor,next;
 for(int k=1;k<=J;k++){
   acb_add_si(divisor.z,shift.z,k,bits);
   acb_mul_si(divisor.z,divisor.z,k,bits);
   acb_mul(next.z,f.z,lambda.z,bits);
   acb_submul_si(next.z,older.z,(k-M-2)*N,bits);
   acb_neg(next.z,next.z);
   acb_div(older.z,next.z,divisor.z,bits);
   acb_swap(f.z,older.z);
   acb_addmul_si(DF.z,f.z,k,bits);
   acb_add(F.z,F.z,f.z,bits);
 }
 demand(arb_lt(((lambda.modulus()+R(N)*(J+6))*2).r,R(J*J).r));
 R epsilon=f.modulus()+older.modulus();
 F.inflate(2*epsilon); DF.inflate((2*J+10)*epsilon);
 C H(1),DH,h(1),back,rem;
 auto coefficient=[&](int degree){
   acb_add_si(divisor.z,shift.z,degree,bits);
   acb_mul_si(divisor.z,divisor.z,degree,bits);
 };
 for(int k=1;k<=N;k++){
   coefficient(M+2-k);
   acb_mul(next.z,back.z,divisor.z,bits);
   acb_addmul(next.z,lambda.z,h.z,bits);
   acb_div_si(back.z,next.z,-N*k,bits);
   acb_swap(h.z,back.z);
   acb_add(H.z,H.z,h.z,bits);
   acb_submul_si(DH.z,h.z,k,bits);
 }
 coefficient(M+1-N);
 acb_mul(rem.z,back.z,divisor.z,bits);
 acb_addmul(rem.z,h.z,lambda.z,bits);
 coefficient(M-N);
 R defect=rem.modulus()+divisor.modulus()*h.modulus();
 coefficient(M);
 R gap=R(N-5)-(lambda.modulus()+divisor.modulus())/(N+1);
 demand(arb_is_positive(gap.r));
 R bound=defect/gap;
 H.inflate(bound/(N+1));DH.inflate(bound);
 acb_addmul_si(DH.z,H.z,M,bits);
 acb_mul(rem.z,H.z,DF.z,bits);
 acb_submul(rem.z,DH.z,F.z,bits);
 R absw=rem.modulus(), power;
 arb_ui_pow_ui(power.r,radius,j+2,bits);
 R tau=t*t, b2=beta*beta;
 R B=absw*absw*exponential(R(-N)-circle*t/2)/(power*(tau+half*half));
 R det;
 switch(j){
  case 0:det=tau;break;
  case 1:det=t*beta;break;
  case 2:det=b2-t;break;
  case 4:det=(b2*b2-10*b2*t+9*(tau+1))/(tau+1);break;
  default:exit(2);
 }
 return det*B-t/(exponential(2*circle*t)+(j==1?1:-1));
}
using Quadrature=vector<pair<R,R>>;
void append(Quadrature& grid,int order,R start,R end){
 for(int i=0;i<order;i++){
   R v,w;
   arb_hypgeom_legendre_p_ui_root(v.r,w.r,order,i,bits);
   R x=start+(end-start)*(v+1)/2;
   grid.emplace_back(x,x*x*x*w*(end-start)/(2*circle*circle));
 }
}
int main(int argc,char**argv){
 demand(argc==3);
 bits=atoi(argv[1]);int profile=atoi(argv[2]);
 demand(bits==256||bits==512);
 arb_const_pi(circle.r,bits);
 setbuf(stdout,nullptr);
 printf("FLINT %s precision %ld profile %d\n",FLINT_VERSION,bits,profile);
 if(profile<0){
  for(int j:{1,2,4,0})for(int b:{-3,0,1,16,75,180,235,300,360}){
   printf("D %d %d ",j,b);mode(j,1,b).show();puts("");
  }
  return 0;
 }
 bool extended=profile==1;
 const int split=extended?256:160, freq=extended?7:6, cutoff=extended?360:235;
 const int P=extended?420:248;
 Quadrature finite,high;
 append(finite,extended?320:172,0,R(1)/4);
 append(finite,extended?560:316,R(1)/4,1);
 append(high,extended?460:254,0,1);
 R zeta; arb_zeta_ui(zeta.r,3,bits);
 R bose=(0-zeta)/(8*circle*circle*circle*circle*circle);
 for(int j:{1,4,2,0}){
  if(extended&&j==0)continue;
  const int count=(split+j)/2;
  vector<R> integrals(count+P);
  atomic<int> index(0);
  auto work=[&](){
   for(int a;(a=index.fetch_add(1))<count+P;){
    bool tail=a>=count;
    int k=2*a+1-j;
    if(!tail&&((j==1&&k==0)||(j==2&&abs(k)==1))){
     integrals[a]=j==1?3*bose/4:bose;
     continue;
    }
    R length,range;
    if(tail){
      R angle=R(2*(a-count)+1)/(4*P),ct;
      arb_cos_pi(ct.r,angle.r,bits);
      length=ct*cutoff/split;
      range=cutoff;
    }else{
      length=k<(extended?52:40)?R(freq):R(cutoff)/k;
      range=k*length;
    }
    R integral;
    for(auto&pt:(tail?high:finite)){
     R x=pt.first*length;
     R val=mode(j,x*x,range*pt.first);
     arb_addmul(integral.r,pt.second.r,val.r,bits);
    }
    R scale=tail?R(cutoff):length;
    integrals[a]=integral*scale*scale*scale*scale;
   }
   flint_cleanup();
  };
  thread t1(work),t2(work),t3(work);
  work();t1.join();t2.join();t3.join();
  for(int i=0;i<count+P;i++){
   printf("%c %d %d ",i<count?'L':'J',j,i<count?1-j+2*i:i-count);
   integrals[i].show();puts("");
  }
 }
 return 0;
}
