#include "functions.hpp"
int main(){
    Precision bits(1536);
    flint_set_num_threads(1);
    for(int m:{2,3,4,5,6,7,8,9,10,11,12,16,24,32,48,64}){
        N=m+130;
        Spectrum H(m);Moments M(m);
        R x(H.search(m)),e=H.verify(m,x);
        V p=H.poly(H.vector_at(mid(x),m));
        Profile a(p,e,m),b(reverse_mode(p,m,m),e,-m);
        auto [raw,delta]=M.rates(a,b,m,0);
        R diagonal=inflate(M.eval(powp(z,7)*a.g*b.g).re()*(e-2-R(3*m*m)/4)*sqrt(R(15))/96,R("1e-62"));
        std::cout<<m<<" "<<decimal(raw.re())<<" "<<decimal(diagonal)<<" "
                 <<decimal(delta.re()-diagonal)<<" "<<decimal(delta.re()/raw.re())<<"\n";
    }
    flint_cleanup_master();
}
