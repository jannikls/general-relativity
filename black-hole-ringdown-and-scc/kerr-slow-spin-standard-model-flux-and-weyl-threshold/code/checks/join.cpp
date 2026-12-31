#include "ball.hpp"
#include <complex>
using C=std::complex<double>;
using namespace std;
A q(int a,int b=1){return A(a)/b;}
A cut(A a,A b,int k,int n){return hull(a+(b-a)*k/n,a+(b-a)*(k+1)/n);}
int twice;
A ray(Z B,Z T,A E,int n){
 const A U=7,d=q(2,5);
 A du=(U+d)/n;
 Z v=Z(1,1)/sqrt(A(2));
 A out=(sq(d)-sq(U))/2-5*pi()*T.re()/4;
 A start;
 Z H(err(A(0),q(1,1000)),err(A(0),q(1,1000)));
 for(int sign:{1,-1}){
  A s=sign*twice*E/2; Z B1=B+H*(T-I*s)/2;
  Z C0=-I*T/2-3*s/2,C2=-I*(T*T-(sq(q(twice,2))-1)*sq(E)+2*I*s*T)/4;
  A b0=q(1001,1000),M=up(ab(C0)+b0*ab(B1)/U+sq(b0)*ab(C2)/sq(U));
  out=out+b0*ab(B1)/U+sq(b0)*ab(C2)/(2*sq(U))+d*M/U+(sq(sq(d)/4+M)+sq(E)/4)/(2*sq(U));
  auto frame=[&](int k){
   if(k==n)return U/2;
   C z(du.val()*k-d.val(),d.val()),w=z*C(sqrt(.5),sqrt(.5));
   C V=z*z/4.+C(C0.re().val(),C0.im().val())+C(B1.im().val(),-B1.re().val())/w+C(C2.re().val(),C2.im().val())/(w*w);
   return dy(sqrt(abs(V)+.02));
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
  T=conj(T); B=conj(B);
 }
 check(arb_is_finite(out.a),"finite");return up(out);
}
void each(int argc,char**argv){
 prec=atoi(argv[1]);printf("FLINT %s bits %ld workers 1\n",FLINT_VERSION,prec);
 for(int k=0;k<3;k++){
  int nb=k==2?1:26,nt=k==1?1:16,ne=k?3:1;
  A best=-100;
  for(int i=0;i<nb;i++)for(int j=0;j<nt;j++)for(int f=0;f<ne;f++){
   A E=k?cut(0,q(1,16),f,ne):q(1,16);
   A b=k==2?A(1):cut(q(-3,10),1,i,nb);
   A t=k==1?A(1):cut(0,1,j,nt);
   Z B(b,err(A(0),q(1,128))),T(err(t,q(1,1000)),err(A(0),q(1,1000)));
   A z=ray(B,T,E,k==2?1024:480);
   best=hi(best,z);
  }
  printf("tube %d bound ",k);best.print();puts("");fflush(stdout);
  check(best<(k==0?q(240,100):k==1?-q(7,10):-q(1,4)),"tube exponent");
 }
 auto moment=[](int n){A x=4;for(int j=1;j<=n;j++)x=x*(4*j);return x;};
 A integral=262*pow(A(700),6)+2*3*32*(pow(A(500),6)*(moment(0)+moment(1))+64*(moment(9)+moment(10)));
 A comp=pow(A(10),11)*pow(A(10),13)*pow(A(10),23)*integral*4*pow(A(10),-78);
 A K=160,tail=pow(A(10),10)*pow(K,4)*exp(-K/2)/(1-16*exp(-K/2));
 A far=pow(A(10),15)*exp(A(3000+100-100000));
 printf("shell charge ");tail.print();printf(" d charge ");far.print();printf(" moment ");integral.print();printf(" comparison ");comp.print();puts("");
 A total=2*tail+2*far+comp;
 printf("matching error ");total.print();puts("");
 check(total<pow(A(10),-10),"join");
 check(1000*exp(A(16)*q(240,100)+4)<pow(A(10),23),"radial prefactor");
}
int main(int argc,char**argv){for(int j:{1,2,4}){twice=j;printf("SPIN2 %d\n",j);each(argc,argv);}return 0;}
