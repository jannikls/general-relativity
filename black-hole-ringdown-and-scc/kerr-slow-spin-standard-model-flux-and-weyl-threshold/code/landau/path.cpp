#include "ball.hpp"
#include <mutex>
using namespace std;
// Log norm along a polygon in w=z/sqrt(L), using a unit tangent and a continuous positive frame.
A q(int x,int y=1){return A(x)/y;}
A span(int i,int n){return hull(q(i,n),q(i+1,n));}
A mid(A a){A b;arb_get_mid_arb(b.a,a.a);return b;}
A cost(A T,A B,A D,A S,int face,int refine){
 vector<Z> path;
 auto vertex=[&](int a,int b){path.emplace_back(q(a,1000),q(b,1000));};
 if(!face){
  vertex(-325,0);vertex(-307,153);vertex(-246,316);vertex(-127,504);vertex(104,757);vertex(2522,2802);vertex(3800,4000);
 }else vertex(-950,0);
 vertex(5000,5000);
 const A U=5*sqrt(A(2));
 A out=-25-5*pi()*T/4,start;
 for(int sign:{1,-1}){
  A s=sign*S;
  Z C0=-I*T/2-3*s/2,C2=-I*(sq(T)+sq(D)-sq(s)+2*I*s*T)/4;
  A M=up(ab(C0)+ab(B)/U+ab(C2)/sq(U));
  out=out-B/(sqrt(A(2))*U)+ab(C2)/(2*sq(U))+(sq(M)+sq(D)/4)/(2*sq(U));
  auto V=[&](Z w){Z a=w+T/w;return -a*a/4-B/w+3*I*s/2+(sq(s)-sq(D)-2*I*s*T)/(4*w*w);};
  auto frame=[&](Z w){return mid(sqrt(ab(V(w))+q(1,500)));};
  A f=frame(path[0]);
  if(sign==1)start=f;else out=out+D*ab(log(f/start))/2;
  for(size_t j=1;j<path.size();j++){
   Z z=path[j-1],v=path[j]-z;
   int n=refine*(60+int(380*ab(v).val()));
   A h=ab(v)/n; Z unit=v/ab(v);
   for(int i=1;i<=n;i++){
    Z w=z+v*span(i-1,n);
    A b=i==n&&j+1==path.size()?U/2:frame(z+v*q(i,n));
    check(0<f&&0<b,"path frame");
    A F=hull(f,b);
    out=out+h*up(sqrt(sq(up(ab(sq(F)+unit*unit*V(w))))+sq(up(ab(D*(b-f)/h))))/(2*F));
    f=b;
   }
  }
 }
 return up(out);
}
int main(int argc,char**argv){
 prec=atoi(argv[1]);int nt=atoi(argv[2]),ref=atoi(argv[3]);
 printf("FLINT %s bits %ld workers %d refinement %d\n",FLINT_VERSION,prec,nt,ref);
 // L>=36. B=1 or T=1. The negative B edge costs only frequency decay.
 for(int face=0;face<3;face++){
  int count=face==0?25:face==1?24:6;
  int Ns=face==0?4:2;
  vector<A> excess(count*Ns);
  atomic<int> idx{0}; auto work=[&](){
   for(;;){
    int k=idx++;if(k>=count*Ns)break;
    int i=k/Ns;
    A t=face?A(1):i<4?span(i,256):i<7?span(i-3,64):i<13?span(i-5,32):span(i-9,16);
    A b=!face?A(1):face==1?span(i,count):-span(i,count)/12;
    A a=cost(t,b,span(0,1)/36,span(k%Ns,Ns)/18,face,ref);
    excess[k]=a+(!face?q(193,100)+2*t:face==1?q(255,100):q(23,10));
   }flint_cleanup();
  };
  vector<thread> pool;for(int k=1;k<nt;k++)pool.emplace_back(work);work();for(auto&th:pool)th.join();
  A worst=-100;
  for(int i=0;i<count;i++){
   A mx=-100;for(int k=0;k<Ns;k++)mx=hi(mx,excess[i*Ns+k]);
   worst=hi(worst,mx);
   if(i<5||!(mx<0)){printf("face %d row %d excess ",face,i);mx.print(10);puts("");}
  }
  printf("face %d maximum excess ",face);worst.print(14);puts("");fflush(stdout);
  check(worst<0,"real tail");
 }
}
