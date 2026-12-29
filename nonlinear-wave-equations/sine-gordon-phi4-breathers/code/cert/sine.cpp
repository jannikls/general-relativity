#include "arb_core.hpp"
#include <iostream>
using namespace ball;
using B=Arb;
int main(){
    try{
        Precision bits(448);
        B s=0,w=1;
        for(int j=0;j<=60;j++){
            B t=10-B(8)/(j+1)+B(6)/(2*j+1);
            if(j>0)require(t>6 && t<12,"multiplier");
            s=s+w*t;
            if(j==4)require(abs(s+B(1118)/945)<B("1e-125"),"alternating prefix");
            w=-2*w/((j+1)*(j+1));
        }
        // Every tail multiplier is <12. After index 60 the ratio for |w| is <1/2.
        B e=24*abs(w);
        B mu=inflate(s,e);
        require(e<B("1e-130") && mu<-B(1118)/945,"tail or sign");
        B ell=(B(2)/3+B(40)/3-6)/20;
        require(abs(ell-B(2)/5)<B("1e-125"),"resonance");
        std::cout << "ell " << ell.canonical(30)
                  << "\nKmu " << mu.canonical(100)
                  << "\nresidue " << (mu/2).canonical(100)
                  << "\nhalf_jump " << (pi()*mu/2).canonical(100)
                  << "\ncenter_factor " << (pi()*abs(mu)).canonical(100)
                  << "\n";
        return 0;
    } catch (const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
