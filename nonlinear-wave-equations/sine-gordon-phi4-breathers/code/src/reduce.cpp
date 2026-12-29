#include "arb_core.hpp"
#include <fstream>
#include <iostream>
using namespace ball;
using A=Arb;
A ln(A a){A y;arb_log(y.v,a.v,precision);return y;}
A get(std::string file,std::string name){
    std::ifstream f(file+".txt");
    std::string row;
    while(std::getline(f,row)){
        if(!row.starts_with(name+" ["))continue;
        size_t i=name.size()+2,j=row.find(','),h=row.find("]e-");
        require(j>i&&h>j&&h<row.size(),"encoding");
        A lo(row.substr(i,j-i)),hi(row.substr(j+1,h-j-1));
        require(arb_is_exact(lo.v)&&arb_is_exact(hi.v)&&abs(hi-lo)<3&&lo<hi,"bracket");
        return hull(lo,hi)/power(A(10),std::stoi(row.substr(h+3)));
    }
    throw std::domain_error(name);
}
void emit(std::string key,A a,int n=64){
    if(!(a.disjoint_from_zero()&&(upper(a)-lower(a))*power(A(10),n)<A("0.3")))
        throw std::domain_error(key+" "+a.str(76));
    std::cout<<key<<" "<<a.canonical(n)<<"\n";
}
void calculate(){
    Precision prec(480);
    A p=get("outer","P"),z=get("outer","CZ"),q=get("outer","Jq");
    A coeff=get("bessel","K_mu"),k=sqrt(A(8)),r=coeff/2;
    A w=get("base","K=2Res"),gamma;arb_const_euler(gamma.v,precision);
    A fp=inflate(get("inner","G_partial")+r*get("inner","G_tail_per_res"),A("1e-80"));
    A lognum=r*get("inner","log_per_res");
    A core=(fp-lognum*(ln(k)+gamma))/(k*coeff*p);
    A shift=-3*k*z/2,prop=(9*p-4*q)/(2*k),c2=core+shift+prop;
    emit("sg.K_mu",coeff);emit("sg.K_eps",coeff/p);emit("sg.M_abs",abs(r));
    emit("sg.kP",k*p);emit("sg.leading",pi()*abs(coeff));emit("sg.p_log",-17*k/30);
    emit("sg.c1",-17*k/(30*p));emit("sg.fp",fp);emit("sg.core",core);
    emit("sg.shift",shift);emit("sg.propagation",prop);emit("sg.c2",c2);
    k=sqrt(A(3));
    A pl=-142*k/45;
    A cut("1e-70"),extra=12*(A("1e20")*cut-2*ln(cut)*A("2.5e-33"));
    require(extra<A("1e-29"),"well finite part");
    A finite=inflate(get("base","finite2"),upper(extra));
    core=(finite/(k*w)+pl*(ln(k/2)+gamma))/p;
    shift=-65*k*(p*z-A(1)/6)/(6*p);prop=(4*p-12*q/5)/(2*k);
    emit("well.K",w,31);emit("well.half",pi()*w/2,31);
    emit("well.kP",k*p);emit("well.leading",pi()*p*w,30);
    emit("well.p_log",pl);emit("well.c1",pl/p);emit("well.core",core,25);
    emit("well.shift",shift);emit("well.propagation",prop);emit("well.c2",core+shift+prop,25);
}
int main(){try{calculate();flint_cleanup_master();}catch(std::exception& e){std::cerr<<e.what();return 1;}}
