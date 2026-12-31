#include "ball.hpp"
#ifndef JJ
#error JJ
#endif
#include <mutex>
using namespace std;
A center(A x){A r;arb_get_mid_arb(r.a,x.a);return r;}
struct Cell {A h,t,b;int kind;};
A q(int a,int b=1){return A(a)/b;}
A cut(A a,A b,int k,int n){return hull(a+(b-a)*k/n,a+(b-a)*(k+1)/n);}
A sqpos(A x){A a;arb_sqr(a.a,x.a,prec);arb_nonnegative_part(a.a,a.a);return a;}
A evalBox(Cell c,int n,int fidx){
 const A H=c.h,T=c.t,B=c.b,E=cut(0,q(1,16),fidx,4),U=7;
 A d=c.kind?center(q(2,5)-39*H/100):center(hi(center(q(16,100)-7*H/10),center(q(44,100)-53*H/100+3*T/10)));
 if(! (0<d+H/sqrt(A(2))))return 99;
 A du=(U+d)/n;
 Z v=Z(1,1)/sqrt(A(2));
 A out=(sq(d)-sq(U))/2-pi()*(T/4+ab(T));
 A start;
 for(int sign:{1,-1}){
  A s=sign*q(JJ,2)*E; Z B1=Z(B+H*T/2,-s*H/2);
  Z C0(-3*s/2,-T/2),C2(s*T/2,((sq(q(JJ,2))-1)*sq(E)-sq(T))/4);
  // 1/w <= b0/u on u>=U
  A b0=1/(1-H/(sqrt(A(2))*U)),M=up(ab(C0)+b0*ab(B1)/U+sq(b0)*ab(C2)/sq(U));
  out=out+b0*(A(0)<B1.re()?ab(B1.im()):ab(B1))/U+sq(b0)*ab(C2)/(2*sq(U))+ab(d)*M/U+(sq(sq(d)/4+M)+sq(E)/4)/(2*sq(U));
  auto frame=[&](int k){
   if(k==n)return U/2;
   Z z(center(du*k-d),center(d)),w=z*v-center(Z(H).re());
   Z V=z*z/4+Z(center(C0.re()),center(C0.im()))-I*Z(center(B1.re()),center(B1.im()))/w+Z(center(C2.re()),center(C2.im()))/(w*w);
   return center(sqrt(ab(V)+q(2,100)));
  };
  A a=frame(0);
  if(sign==1)start=a;else out=out+E*ab(log(a/start))/2;
  for(int i=1;i<=n;i++){
   A b=frame(i);check(0<a && 0<b,"frame");
   A f=hull(a,b);Z z(hull(du*(i-1)-d,du*i-d),d),w=v*z-H;
   Z V=z*z/4+C0+(C2/w-I*B1)/w;
   A g=up(sqrt(sq(up(ab(sq(f)+V)))+sq(up(ab(E*(b-a)/du))))/(2*f));
   out=out+du*g;a=b;
  }
 }
 if(!arb_is_finite(out.a))return A(99);
 return up(out);
}
mutex guard0;
int leaves[2]={},skips=0,fails=0;
A mx[2]={-100,-100};
void refine(Cell x,int lvl){
 auto [h,t,b,k]=x;
 A Q=sq(h)/4-t;
 if(q(1,2)<Q && 2*h+sq(h)/16<sq(Q)){lock_guard<mutex> lk(guard0);skips++;return;}
 A y=-100;for(int l=0;l<4;l++){y=hi(y,evalBox(x,lvl<2?280:lvl<4?560:1120,l)); if(!(y<(k?-q(7,10):-q(1,2)))&&lvl<6)break;}
 if(y<(k?-q(7,10):-q(1,2))||lvl>=6){
  lock_guard<mutex> lk(guard0);
  if(!(y<(k?-q(7,10):-q(1,2)))){++fails;}
  mx[k]=hi(mx[k],y);leaves[k]++;return;
 }
 for(int j:{0,1}){
  auto half=[&](A w){A m;arb_get_mid_arb(m.a,w.a);return j?hull(m,up(w)):hull(-up(-w),m);};
  if(lvl%2==0)refine({half(h),t,b,k},lvl+1);
  else if(k)refine({h,t,half(b),k},lvl+1);
  else refine({h,half(t),b,k},lvl+1);
 }
}
int main(int argc,char**argv){
 prec=atoi(argv[1]);int nt=atoi(argv[2]);
 printf("FLINT %s bits %ld workers %d\n",FLINT_VERSION,prec,nt);
 vector<Cell> jobs;
 for(int j=0;j<21;j++){
  A h=cut(0,q(21,5),j,21);
  for(int i=-15;i<10;i++)jobs.push_back({h,cut(0,1,i,10),1,0});
  for(int i=-4;i<10;i++)jobs.push_back({h,1,cut(0,1,i,10),1});
 }
 atomic<int> next(0);
 auto work=[&](){for(;;){int j=next++;if(j>=int(jobs.size()))break;refine(jobs[j],0);
 if(j%100==0){lock_guard<mutex> lk(guard0);printf("job %d leaves %d %d skipped %d misses %d\n",j,leaves[0],leaves[1],skips,fails);fflush(stdout);}}flint_cleanup();};
 vector<thread> pool;for(int i=1;i<nt;i++)pool.emplace_back(work);work();for(auto&th:pool)th.join();
 for(int k:{0,1}){printf("face %d leaves %d upper ",k,leaves[k]);mx[k].print();puts("");}
 printf("skipped %d misses %d\n",skips,fails);
 return fails!=0;
}
