#include "local.hpp"
// Explicit error at finite log b. All large exponentials needed only as
// inequalities. eta dominates b^-1, TR/b, 1/R and exp(-lambda*length).
void point(int exponent,int T,int tenth){
 Ball L=pow(Ball(10),exponent), u=Ball(tenth)/10,w=u/sqrt(L);
 Ball e=root(w,3),delta=e,eta=dec("1e-100");
 Ball lr=(L-log(w))/2,len=lr+log(delta/(1+e)),lm=sqrt(1-9*sq(w));
 must(log(Ball(T))+lr-L<log(eta) && -L<log(eta) && -lr<log(eta)
      && -lm*len<log(eta) && log(Ball(2))<log(delta)+lr && e<1,"profile scales");
 // error in Y/r, from launch, then Duhamel versus a constant matrix
 Ball dh=6*log((1+e)/e)+4/e+1/(2*sq(e))+4*eta*pow(1+1/e,3)*len;
 Ball err=sqrt(Ball(2))*(2*e+(w*(dh+3*eta*len)+sq(delta)/2)/(1-eta));
 // compare the growing projector to (1,0) exp(-9u^2/4)
 Ball d=exp(-9*sq(u)/4),g=exp(-9*sq(w)*len/(1+lm));
 Ball pr=(1+1/lm)/2,off=3*w/(2*lm);
 err=err+abs(g*pr-d)+2*g*off+g*abs(1-pr)+10*eta;
 // normalized transition from delta to T, initialized with J0 and J1
 Ball z=sq(delta)/2;
 err=err+d*(abs(1-bessel(0,z))+abs(bessel(1,z)))+
     (w*(14+32*eta)*log(T/delta)+eta*T*T/2)/(1-eta);
 z=Ball(T*T)/2;
 Ball amp=T*d*sqrt(sq(bessel(0,z))+sq(bessel(1,z))), dev=T*err;
 Ball k=Ball(1)/(T*T);
 must(dev<amp && 69*w*eta<1,"exit");
 Ball lower=sq(amp-dev)*(1-k)/(1+k)/4-sq(eta)/2;
 Ball upper=sq(amp+dev)*(1+k)/(1-k)/4;
 Ball limit=sq(d)/pi();
 must(0<lower && lower<limit && limit<upper && upper-lower<dec("0.002"),"profile");
 cout<<"PROFILE "<<bits<<" "<<exponent<<" "<<T<<" "<<tenth<<" "<<box(lower,16)<<" "<<box(upper,16)<<" "<<box(limit,16)<<endl;
}
void asymptotic(){
 Ball coeff=1/(24*sq(pi())*sqrt(2*pi()));
 Ball gauss=sqrt(pi()/(Ball(9)/2))/(2*pi())/(8*sq(pi()));
 must(meets(coeff,gauss),"constant");
 for(int b:{2,4,8,16,32,64,128,100000000}){
  Ball L=log(Ball(b)),A=cosh(L),B=-sinh(L);
  must(meets(sq(B-A),sq(Ball(b))) && meets(sq(B+A),1/sq(Ball(b))),"IR phase");
 }
 Ball b=pow(Ball(10),8),L=log(b),w=1/(5*sqrt(L));
 Ball rb=sqrt(40*sqrt(L)/b),R=sqrt(b/w),a=1/(1-rb);
 must(18<L && w<dec("0.048") && 40000<R && rb<dec("0.002")
     && log(40*sqrt(L))<3*L/10 && 32*rb<1 && 68+192/b<69,"scales");
 Ball t1=a*(w*(3+Ball(23)/2)+sq(64/R)),t2=a*(w*(3+Ball(46)/64)+Ball(1)/2);
 Ball loss=sq(a)*(9*dec("0.65")/25+136*sq(w)+(3+46/R)*w+Ball(1)/4);
 Ball ss=1/(4*exp(loss)*sqrt(Ball(6))),bb=(ss-1/(ss*sq(R)))/2;
 must(t1<dec("0.71") && t2<dec("0.69") && loss<1 && dec("0.037")<ss && dec("0.0184")<bb && 69*w/R<4,"slope");
 Ball q=exp(-2*pi()*b/(40*sqrt(L)));
 must(q<dec("1e-4") && 5/(2*b)<1/(40*sqrt(L)),"thermal");
 Ball floor=sq(bb*(1-2*q))*7/(320*sq(pi()));
 must(dec("7e-7")<floor,"floor");
 cout<<"FLOOR "<<bits;
 for(auto x:{coeff,rb,R,t1,t2,loss,ss,bb,floor})cout<<" "<<box(x,25);
 cout<<endl;
 for(int u:{1,3,7}){
  point(36,64,u);
  point(60,256,u);
 }
}
