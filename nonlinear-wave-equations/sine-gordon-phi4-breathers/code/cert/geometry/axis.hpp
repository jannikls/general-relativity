#pragma once
#include "shoot.hpp"
void real(int k,int side){
    Precision work(512);Path p(shot(k,side));
    int nodes=0;
    for(int j=0;j<3000 && p.x<48;++j){
        A left=p.q;
        auto r=p.step(1,48,168);
        if(r.q.contains_zero()){
            require(r.v.disjoint_from_zero() && left.disjoint_from_zero() && p.q.disjoint_from_zero(),"node box");
            if(left*p.q<0)nodes++;
        }
    }
    require(arb_equal_si(p.x.v,48) && nodes==k,"node count");
    A sign=k?-1:1;
    std::cout<<"real "<<k<<" "<<side<<" nodes="<<nodes<<" U="<<p.U().str()<<" robin="<<p.robin().str()<<"\n";
    require(sign*p.U()>0 && abs(p.U())<A("1e-19"),"at R");
    if(side<0)require(sign*p.robin()>A("1e-60"),"positive Robin");
    if(side>0)require(sign*p.robin()<0,"negative Robin");
    if(!side)std::cout<<"Q"<<k<<" "<<shot(k).canonical(40)<<"\nS"<<k<<" "<<(2*shot(k)/sqrt(A(3))).canonical(40)<<"\n";
}
void axis(int k){
    Precision work(512);Path p(shot(k));
    bool ok=false;
    for(int j=0;j<4000;++j){
        if(!ok && p.q>2000){
            A w=p.v/p.q-p.q/sqrt(A(2));
            require(abs(w)<16 && p.x>A("0.12") && p.q<3000,"early cone");
            ok=true;
        }
        if(p.q>A("1e18")){
            A w=p.v/p.q-p.q/sqrt(A(2));
            require(ok && abs(w)<16,"late cone");
            A h=p.x+1/(p.q/sqrt(A(2))+hull(A(-16),A(16)));
            require(h<top(k) && h>top(k)-A("1e-8"),"grid height");
            std::cout<<"P"<<k<<" "<<h.canonical(31)<<"\n";
            return;
        }
        auto r=p.step(-1,1,170);
        require(r.q>1,"axis");
    }
    throw std::domain_error("axis length");
}
