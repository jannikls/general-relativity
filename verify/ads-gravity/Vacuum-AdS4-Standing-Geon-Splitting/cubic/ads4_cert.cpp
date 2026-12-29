#include <flint/fmpq.h>
#include <grproof/ode_taylor.hpp>
#include <iostream>
#include <sstream>
using namespace grproof;
namespace {
const char* data =
#include "input.inc"
;
struct Fraction {
    fmpq_t q;
    Fraction() { fmpq_init(q); }
    Fraction(const Fraction& a) : Fraction() { fmpq_set(q,a.q); }
    ~Fraction() { fmpq_clear(q); }
    Arb ball() const {
        Arb x;
        arb_set_fmpq(x.v,q,precision);
        return x;
    }
    bool zero() const { return fmpq_is_zero(q); }
    bool equal(const Fraction& b) const { return fmpq_equal(q,b.q); }
    bool opposite(const Fraction& b) const {
        Fraction v;
        fmpq_neg(v.q,b.q);
        return equal(v);
    }
};
Fraction readq(std::istream& in) {
    std::string s;
    Fraction t;
    require(bool(in>>s) && !fmpq_set_str(t.q,s.c_str(),10) &&
            fmpz_sgn(fmpq_denref(t.q))>0,"invalid fraction");
    fmpq_canonicalise(t.q);
    return t;
}
struct Term {size_t i,j,k,l; Arb c;};
constexpr size_t n=6;
std::array<Arb,n> weights;
std::array<int,n> freq;
std::vector<Term> terms;
void parse(bool spectra) {
    std::istringstream in(data);
    int blocks=0,roots=0,jordan=0,ground=0,modes=0;
    for(std::string kind;in>>kind;) {
        if(kind=="term") {
            size_t i,j,k,l;
            require(bool(in>>i>>j>>k>>l) && std::max({i,j,k,l})<n,"term");
            require(j<=k && freq[i]+freq[l]==freq[j]+freq[k],"off resonance");
            terms.push_back({i,j,k,l,readq(in).ball()});
        } else if(kind=="mode") {
            size_t i;
            require(bool(in>>i) && i<n && bool(in>>freq[i]),"mode");
            weights[i]=readq(in).ball();
            require(weights[i]>0,"mode weight");
            ++modes;
        } else if(kind=="ground") {
            int b,m;
            require(bool(in>>b>>m),"ground");
            auto d=readq(in),a=readq(in);
            if(!a.zero()) {
                require((d.equal(a)||d.opposite(a)) && d.ball().disjoint_from_zero(),"nilpotent");
                ++jordan;
            } else {
                require(b==2 && ((m==1 && d.zero()) || (m<=0 && d.ball()>0)),"helical transverse");
            }
            ++ground;
            if(spectra) std::cout<<"w3 "<<b<<" "<<m<<" d "<<d.ball().canonical(14)
                               <<" B "<<a.ball().canonical(14)<<" "<<(a.zero()?"diagonal":"Jordan")<<"\n";
        } else {
            int b=0,w=0,m=0,k=0;
            require(kind=="block" && bool(in>>b>>w>>m>>k) && k>0 && k<=5,"block");
            std::vector<Arb> N;
            std::vector<Fraction> P;
            for(int i=0;i<k;++i) {
                N.push_back(readq(in).ball());
                require(N.back()>0,"metric");
            }
            for(int i=0;i<k*k;++i) P.push_back(readq(in));
            for(int i=0;i<k;++i) for(int j=0;j<i;++j)
                require(P[i*k+j].equal(P[j*k+i]),"symmetry");
            auto det=[&](Arb x) {
                ArbMat A(k,k);
                for(int i=0;i<k;++i) for(int j=0;j<k;++j)
                    A.set(i,j,P[i*k+j].ball()-(i==j?x*N[i]:Arb()));
                Arb y;
                arb_mat_det(y.v,A.v,precision);
                return y;
            };
            Arb prev;
            if(spectra) std::cout<<"roots "<<b<<" "<<w<<" "<<m;
            for(int i=0;i<k;++i) {
                Arb l=readq(in).ball(),h=readq(in).ball();
                require(l<h && (i==0 || prev<l) && h-l<Arb("2e-13"),"isolation");
                require(det(l)*det(h)<0,"bracket");
                if(spectra) std::cout<<" "<<hull(l,h).canonical(10);
                prev=h;
                ++roots;
            }
            if(spectra) std::cout<<"\n";
            ++blocks;
        }
    }
    require(modes==6 && terms.size()==148 && blocks==80 && roots==220 &&
            jordan==6 && ground==10,"coverage");
    if(spectra) {
        Arb shift=-Arb(14703)/17920;
        require(shift<0,"shift");
        std::cout<<"HS "<<shift.canonical(18)<<" blocks "<<blocks<<" roots "<<roots
                 <<" ground "<<ground<<" Jordan "<<jordan<<"\n";
    }
}
auto rhs=[](auto, const auto& y) {
    using T=std::decay_t<decltype(y[0])>;
    std::array<T,2*n> dy{};
    std::array<T,n*n> re{},im{},a{},b{};
    for(size_t j=0;j<n;++j) for(size_t k=j;k<n;++k) {
        re[n*j+k]=y[j]*y[k]-y[n+j]*y[n+k];
        im[n*j+k]=y[j]*y[n+k]+y[n+j]*y[k];
    }
    for(const auto& t:terms) {
        size_t u=n*t.i+t.l,v=n*t.j+t.k;
        a[u]=a[u]+re[v]*t.c;
        b[u]=b[u]+im[v]*t.c;
    }
    for(size_t i=0;i<n;++i) for(size_t l=0;l<n;++l) {
        size_t k=n*i+l;
        dy[i]=dy[i]+b[k]*y[l]-a[k]*y[n+l];
        dy[i+n]=dy[i+n]-a[k]*y[l]-b[k]*y[n+l];
    }
    return dy;
};
void flow(int power2) {
    std::array<Arb,2*n> y{};
    y[0]=1; y[1]=Arb(1)/4;
    Arb t=Arb(1)/power2;
    auto sol=integrate<2*n>(rhs,y,0,t,Arb("1e-14"),9);
    Arb E=0,Q=0,H=0,H0=0,E0=0,Q0=0;
    std::cout<<"tau 1/"<<power2<<" steps "<<sol.steps<<"\n";
    for(size_t i=0;i<n;++i) {
        Arb a=sol.state[i],b=sol.state[i+n];
        Arb q=weights[i]*(a*a+b*b),q0=weights[i]*y[i]*y[i];
        Arb e=freq[i]*q,e0=freq[i]*q0;
        require(e>0,"positive energy");
        E=E+e; E0=E0+e0; Q=Q+q; Q0=Q0+q0;
        H=H+freq[i]*freq[i]*e; H0=H0+freq[i]*freq[i]*e0;
        std::cout<<"E "<<i<<" "<<e.canonical(10)<<"\n";
    }
    require(E.contains(E0) && Q.contains(Q0) && H>H0,"charges / growth");
    std::cout<<"moment gain "<<(H-H0).canonical(9)<<"\n";
}
}
int main(int argc,char** argv) {
    Precision bits(192);
    std::string job=argc>1?argv[1]:"all";
    require(job=="all" || job=="spectrum" || job=="64" || job=="32" || job=="16","job");
    parse(job=="all" || job=="spectrum");
    if(job!="spectrum") {
        for(int p:{64,32,16}) if(job=="all" || job==std::to_string(p)) flow(p);
    }
    terms.clear();
    flint_cleanup_master();
    return 0;
}
