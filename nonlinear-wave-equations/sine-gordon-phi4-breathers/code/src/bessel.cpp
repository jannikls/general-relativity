#include "arb_core.hpp"
#include <flint/arb_hypgeom.h>
#include <iostream>
using namespace ball;
using A=Arb;
void emit(std::string key,A a){
    require(upper(a)-lower(a)<A("1e-80"),"width");
    std::cout<<key<<" "<<a.canonical(76)<<"\n";
}
void calculate(){
    Precision prec(448);
    A k=sqrt(A(8)),j0,j1;
    arb_hypgeom_bessel_j(j0.v,A(0).v,k.v,precision);
    arb_hypgeom_bessel_j(j1.v,A(1).v,k.v,precision);
    A u=2*k/pi(),v=2*k*k/(3*pi()),w=k,i=0,h0=0,h1=0;
    for(int n=0;n<56;n++){
        i=i+w/(2*n+1);h0=h0+u;h1=h1+v;
        w=-2*w/((n+1)*(n+1));
        u=-8*u/((2*n+3)*(2*n+3));v=-8*v/((2*n+3)*(2*n+5));
    }
    i=inflate(i,abs(w));h0=inflate(h0,abs(u));h1=inflate(h1,abs(v));
    A b=10*j0-2*k*j1+6*i/k;
    A s=16*j0-2*k*j1+3*pi()*(j1*h0-j0*h1);
    std::array<A,44> m;
    m[0]=1;
    for(int j=1;j<44;++j)m[j]=m[j-1]*(2*j-1)/(2*j);
    A a=A(1)/6,t=0;
    for(int j=0;j<40;++j){
        A avg=-2*m[j+3]+3*m[j+2]-3*m[j+1]/4;
        require(2*abs(avg)<1,"angular moment");
        t=t-128*(j+1)*a*avg;
        a=-8*a/((2*j+4)*(2*j+5));
    }
    A tail=128*41*abs(a); // twice first omitted majorant, moment <= 1/2
    require(tail<A("1.77e-85"),"tail");
    A coeff=inflate(t,tail);
    require(coeff.contains(s)&&coeff.contains(b)&&b<-1&&arb_overlaps(s.v,b.v),"SG overlap");
    std::cout<<"flat analytic identity (entire transform)\n";
    emit("J0",j0);emit("J1",j1);emit("H0",h0);emit("H1",h1);emit("integral",i);
    emit("K_Bessel",b);emit("K_Struve",s);emit("K_mu",coeff);
    std::cout<<"tail "<<tail.canonical(112)<<"\n";
}
int main(){try{calculate();flint_cleanup_master();}catch(std::exception& e){std::cerr<<e.what();return 1;}}
