#include "budget.hpp"
#include <complex>
// In units L=max(t,|lambda|^(2/3)), w=v*(u+id), v=exp(i*pi/4).
using C=std::complex<double>;
const double d0=.4;
struct Box {A B,T,D,S,bi=0,ti=0;};
A bound(Box p,int count,bool verbose=false){
 const A d=A(2)/5,U=6,h=(U+d)/count; const Z v=Z(1,1)/sqrt(A(2));
 const A T=p.T,B=p.B,D=p.D,S=p.S;
 A total=-sq(U)/2+sq(d)/2-T*pi()*5/4;
 A first;for(int sign:{1,-1}){
  A s=sign*S;Z T(p.T,sign*p.ti),B(p.B,sign*p.bi);
  Z C0=-I*T/2-3*s/2,C2=-I*(T*T+sq(D)-sq(s)+2*I*s*T)/4;
  A M=up(ab(C0)+ab(B)/U+ab(C2)/sq(U));
  total=total+(0<p.B?ab(p.bi)/U:ab(B)/U)+ab(C2)/(2*sq(U))+d*M/U+(sq(sq(d)/4+M)+sq(D)/4)/(2*sq(U));
  auto frame=[&](int i)->A{
    if(i==count)return U/2;
    double x=-d0+(6+d0)*i/count;
    C z(x,d0),w=z*C(sqrt(.5),sqrt(.5));
    C potential=z*z/4.+C(C0.re().val(),C0.im().val())-C(-B.im().val(),B.re().val())/w+C(C2.re().val(),C2.im().val())/(w*w);
    return dy(sqrt(abs(potential)+.012));
  };
  A a=frame(0); if(sign==1)first=a;else total=total+D*ab(log(a/first))/2;
  for(int i=1;i<=count;i++){
   A b=frame(i);check(0<a && 0<b,"frame");
   A f=hull(a,b); Z z(hull(h*(i-1)-d,h*i-d),d),w=v*z;
   Z V=z*z/4+C0-I*B/w+C2/(w*w);
   A g=up(sqrt(sq(up(ab(sq(f)+V)))+sq(up(ab(D*(b-a)/h))))/(2*f));
   total=total+h*g;a=b;
  }
 }
 if(verbose)printf("B %.3g T %.3g D %.3g S %.3g upper %.8g\n",B.val(),T.val(),D.val(),S.val(),up(total).val());
 return up(total);
}
A box(int i,int n){return hull(A(i)/n,A(i+1)/n);}
int main(int argc,char**argv){
 prec=atoi(argv[1]);int N=640;
 printf("FLINT %s bits %ld panels %d\n",FLINT_VERSION,prec,N);
 // The four complex domains for interpolation and Gauss quadrature.
 for(int c=0;c<4;c++){
  A worst=-100;
  // Real/imaginary part boxes in units 1/1000.
  int nb=c?12:20,nt=c==3?10:c?3:2;
  for(int i=0;i<nb;i++)for(int k=0;k<nt;k++){
    A B=(dim[c][0]+(dim[c][1]-dim[c][0])*box(i,nb))/1000;
    A T=(par[c][0]+(par[c][1]-par[c][0])*box(k,nt))/1000;
    Box p{B,T,A(1)/40,hull(0,A(1)/20),hull(-1,1)*dim[c][2]/1000,hull(-1,1)*par[c][2]/1000};
    A a=bound(p,640,argc>3)*40;
    worst=hi(worst,a);
  }
  printf("complex box %d log upper ",c);worst.print();puts("");fflush(stdout);check(worst<boundLog[c],"complex bound");
  ;
 }
 budget();
}
