#include "grproof/arb_core.hpp"
#include <iostream>
using namespace grproof;
namespace {
Arb sq(const Arb &x) { Arb z; arb_sqr(z.v,x.v,precision); return z; }
Arb unit(int i,int N) { return hull(Arb(i)/N,Arb(i+1)/N); }
void geometry(const Arb &x,const Arb &c,const Arb &a) {
  const Arb d=1+x+c, R=(1+c)/2, aa=sq(a), H=1+x+sq(x)+c*d+aa;
  const Arb Y=x*c*d-aa*H, q=Y/H, h=1/H, Q=sqrt(q);
  const Arb v=(1+x)*(x+c)*(1+c)/(2*sqrt(H*Y)), hg=h*q;
  const Arb B=sq(v)-1+h*aa, k=q*sqrt(sq(B)+4*h*aa);
  const Arb e=2*q*aa/(k+q*B), f=h*(aa+e), b=sq(v)+f;
  const Arb P=sq(R)-e, A=sq(R)+aa, Om=a*(1+h*aa)/A;
  require(q>0&&k>0&&(B>0)&&(e>0)&&(P>0),"chart");
  require(100*v>133&&400*v<563,"v");
  require(1000*f>22&&1000*f<27&&(1000*hg>24)&&(1000*hg<29),"f,Hq");
  const Arb T=Arb(45)/1000, Zm=Q*P*Om/k, Zt=Q*(aa+e)/k;
  require(100*16*b*Q*A*T/P<53&&100*16*b*(k/P+hg)>316,"X envelope");
  require(10*(Zm*135/100+Zt*T)<11&&100*(Zm*59/100-Zt*T)>33,"Z envelope");
  require(1000*Zt*T<16&&10000*16*b*Zt*(Q-hg*Zt)*sq(T)<63,"axial");
}
struct Certificate {
  Arb score=10000;
  int tests=0;
  void keep(const Arb &x,const char *label) {
    if (!(x>0)) throw std::domain_error(std::string(label)+" "+x.str());
    arb_min(score.v,score.v,lower(x).v,precision);
    ++tests;
  }
  void verify(const Arb &v,const Arb &y,bool tail) {
    // (D3), after substituting y=vn, w=v^2 and f=1+u-w.
    const Arb w=sq(v), p=1/w, f=hull(Arb(22),Arb(27))/1000;
    const Arb b=w+f, u=b-1;
    // The operator uses h q in W, the polynomial uses f/E = b h q.
    const Arb H=b*hull(Arb(24),Arb(29))/1000;
    const Arb t=sq(y), l=3*y-2;
    const Arb C0=-l*(w*(4-9*t)+8*t);
    const Arb C1=l*(17*t-4)+16*p*t*(2-y), C2=8*p*t*l;
    const Arb C=C0+f*(C1+f*C2);
    const Arb A0=-l*(w*(y*(y*(15*y-46)-12)+24)+16*(2-y)*t);
    const Arb A1=48-96*y-120*t+296*t*y-93*sq(t)+p*t*(128-128*y-224*t)+256*sq(p*t);
    const Arb A2=-16*p*t*(3*t-8*y+4+16*p*t);
    const Arb A=A0+f*(A1+f*A2)-128*H*sq(p*t);
    const Arb Az=256*H*p*u*t;
    const Arb T=4-4*y-3*t, d=12-12*y-5*t-Arb(2)/100;
    const Arb J=256*H*p*t*(4*H*p*t-u*b*T);
    require(C>0&&T>Arb(2)/100&&(d>0),"discarded terms");
    const Arb Csq=sq(C);
    if (tail) {
      // n < -.59 forces j=0 or |j| >= .59, by integrality of m.
      const Arb Z0=sq(Arb(16)/1000);
      require(A-Az*Z0>0&&J<0,"axial A");
      keep(Csq-upper(A)*63/10000+lower(J)*Z0,"axial determinant");
      // For |Z| >= .33, X <= -1.5 Z^2. The remaining term in Z^2 is positive.
      const Arb Amin=A-Az*sq(Arb(11)/10);
      require(Amin>0&&3*Amin+2*J>0,"nonaxial tail");
      keep(Csq,"nonaxial determinant");
      return;
    }
    // X<=.023 everywhere. On the first interval A-Az*Z^2 is positive.
    require(A-Az/25>0,"small Z A");
    Arb nonpos; arb_min(nonpos.v,lower(J).v,Arb(0).v,precision);
    keep(Csq-upper(A)*23/1000+nonpos/25,"small Z");
    for (int i=0;i<36;i++) {
      const Arb Z=(8+36*unit(i,36))/40, z2=sq(Z);
      const Arb U=Z*(53-316*Z)/100, a=A-Az*z2;
      require(2*d*U<a,"quadratic derivative");
      keep(Csq+J*z2+U*(d*U-a),"large Z");
    }
  }
};
}
int main(int argc,char **argv) {
  try {
    require(argc==2 && precision==256,"precision/argument");
    const int id=std::stoi(argv[1]); require(id>=0 && id<256,"id");
    int count=0;
    for (int i=id%16;i<128;i+=16)
      for (int j=id/16;j<128;j+=16)
        for (int k=0;k<64;k++) {
          geometry((21+unit(i,128))/100,1+3*unit(j,128)/100,(20+unit(k,64))/100);
          ++count;
        }
    Certificate cert;
    const Arb v=(532+31*unit(id%16,16))/400;
    for (int i=id/16;i<2048;i+=16)
      cert.verify(v,(-84+148*unit(i,2048))/100,false);
    for (int i=id/16;i<1024;i+=16)
      cert.verify(v,(-88+10*unit(i,1024))/100,true);
    std::cout<<id<<" "<<count<<" "<<cert.tests<<" "<<cert.score.canonical(12)<<"\n";
  } catch (const std::exception &ex) {
    std::cerr<<(argc>1?argv[1]:"?")<<" "<<ex.what()<<"\n";
    return 1;
  }
}
