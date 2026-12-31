#include <flint/arb.h>
#include <flint/flint.h>
#include <iostream>
#include <string>
#include <sstream>
#include <thread>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <sys/resource.h>
using namespace std;
static long bits;
static void check(bool b, const string &what) {
    if (!b) { cerr<<"FAIL "<<what<<endl; exit(1); }
}
struct A {
    arb_t x;
    A(long n=0){arb_init(x);arb_set_si(x,n);}
    explicit A(const string &s){arb_init(x);check(!arb_set_str(x,s.c_str(),bits),"parse "+s);}
    A(const A&o){arb_init(x);arb_set(x,o.x);}
    A& operator=(const A&o){arb_set(x,o.x);return *this;}
    ~A(){arb_clear(x);}
    string str(int d=24)const{
        check(arb_is_finite(x),"nonfinite");
        char *c=arb_get_str(x,d,0);string s(c);flint_free(c);return s;
    }
};
#define BIN(OP,F) A operator OP(const A&a,const A&b){A r; F(r.x,a.x,b.x,bits);return r;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
bool operator<(const A&a,const A&b){return arb_lt(a.x,b.x);}
A sq(const A&a){A r;arb_sqr(r.x,a.x,bits);return r;}
A powi(const A&a,long n){A r;arb_pow_ui(r.x,a.x,n,bits);return r;}
A root(const A&a,long n){A r;arb_root_ui(r.x,a.x,n,bits);return r;}
A ln(const A&a){A r;arb_log(r.x,a.x,bits);return r;}
A ex(const A&a){A r;arb_exp(r.x,a.x,bits);return r;}
A pi(){A r;arb_const_pi(r.x,bits);return r;}
A widen(A a,const A&err){check(0<err,"tail sign");arb_add_error(a.x,err.x);return a;}
A absval(const A&a){A r;arb_abs(r.x,a.x);return r;}
void inside(const A&x,string lo,string hi){check(A(lo)<x && x<A(hi),lo+" < "+x.str()+" < "+hi);}
void out(ostream&o,const string&key,const A&v){o<<key<<"="<<v.str(bits==256?45:85)<<"\n";}
A upper(){A D=8*ex(A(3)/2); return 4*root(3,2)*pi()*root(sq(D/pi()),3);}
A disk(){
    A p=A(11)/100,s=A(122)/100;
    A a=(1-root(1-4*p*(1-p)*(1-ex(0-sq(s))),2))/2;
    return root(16/sq(8*root(pi(),2)*p*s),3)*(0-a*ln(a)-(1-a)*ln(1-a));
}
void constants(ostream&o){
    A C=upper(), c=disk(), P=pi();
    A old=5*P/(4*root(6,2)), newer=P/2;
    A coef=2*sq(16*P)/(32*sq(P));
    check(arb_contains_si(coef.x,16) && 15<coef && coef<17,"coefficient");
    inside(old,"1.603","1.604");inside(newer,"1.570","1.571");
    inside(c,"0.46790","0.46791");inside(C,"110.329","110.330");
    inside(1/powi(C,3),"7.4460e-7","7.4461e-7");
    out(o,"occupation_factor",coef);out(o,"quadrature_bound",old);out(o,"shifted",newer);
    out(o,"jet_gain",ln(2/(1+ex(-1))));out(o,"disk_lower",c);out(o,"finite_upper",C);
    out(o,"inverse_cube",1/powi(C,3));out(o,"dyadic_upper",42*root(1024/sq(P),3));
    out(o,"photon_TV_factor",2*root(6/P,2));
    A H=0; // Convex tiling check on a long prefix at X=1
    for(long l=2;l<=8192;l++){
        A W=A(l-1)*l*(l+1)*(l+2),u=A(l)*l+l-2;
        check(sq(u)<W && powi(A(l),4)<W,"spectrum");
        A m=2/(W*(1+root(1+4/W,2)));
        H=H+(2*l+1)*((1+m)*ln(1+m)-m*ln(m));
    }
    check(H<sq(P)/2,"prefix"); out(o,"prefix_X1_l8192",H);
    // Rational identities for the positive/signed reproducer parameters.
    for(long b=1;b<=8192;b++){
        long m=(b+1)/2, d=2*m+b-2;
        check(m+b<=3*m && (d+1)*(2*d+1)<=8*b*b,"cubature");
    }
}
string speed(long vi){
    A v=A(vi)/10, w=sq(v), delta=1-w, g=0,e=0,G=0,E=0;
    long N=2*bits;
    A power=1;
    // Direct transverse-polarization series, k=0,...,N-1
    for(long k=0;k<N;k++){
        A a=power*(k+1)*8/((2*k+1)*(2*k+3));
        g=g+a*sq(w)/(2*k+5); e=e+a*w;
        power=power*w;
    }
    A dt=8*power*(N+1)/sq(delta);
    g=widen(g,dt);e=widen(e,dt);
    // Positive Legendre moments of two distinct boosted kernels.
    // J(l,l)=l!/(2l+1)!!, J(k+2,l)/J(k,l) follows from Rodrigues.
    A first=1;
    A mt=powi(v,2*N)*sq(2*N+2)/powi(1-v,3);
    for(long l=1;l<N;l++){
        first=first*v*l/(2*l+1);
        A z=first,F=0;
        for(long k=l;k<2*N;k+=2){
            F=F+z*((l%2)?A(k+1):A(k+1)*(k+2)/2);
            z=z*w*(k+1)*(k+2)/((k+2-l)*(k+3+l));
        }
        F=widen(F,mt);
        A T=4*(2*l+1)*sq(F*delta)/(l*(l+1));
        if(l%2) E=E+T; else G=G+T*sq(delta)/((l-1)*(l+2));
    }
    A ratio=w*powi(1+A(1)/N,5);check(ratio<1,"series ratio");
    A tail=4*(2*N+1)*powi(A(N+2),4)*power/powi(1-v,6)/(1-ratio);
    G=widen(G,tail); E=widen(E,tail);
    A tol=1/powi(2,bits*3/4);
    check(arb_overlaps(g.x,G.x)&&arb_overlaps(e.x,E.x),"direct vs spectral");
    check(absval(g-G)<tol && absval(e-E)<tol,"absolute precision");
    check(!arb_overlaps(g.x,(2*G).x)&&!arb_overlaps(e.x,(E/2).x),"factor mutants");
    ostringstream s;s<<"v=0."<<vi<<" N="<<N<<" max_discrepancy_lt_2^-"<<bits*3/4<<"\n";
    out(s,"gravity_direct",g);out(s,"gravity_angular",G);
    out(s,"photon_direct",e);out(s,"photon_angular",E);
    out(s,"direct_tail",dt);out(s,"moment_tail",mt);out(s,"spectral_tail",tail);
    s<<"overlap=PASS factor_mutants=REJECTED\n";return s.str();
}
void astro(ostream&o){
    A P=pi(),C=upper(),G("6.67430e-11"),h("6.62607015e-34"),c(299792458),
      Ms=A("1.3271244e20")/G,me("9.1093837139e-31"),alpha("0.0072973525643");
    A TV=2*root(6/P,2);
    for(long mass:{10L,4297000L,6500000000L}){
        A M=Ms*mass,S=8*sq(P)*G*sq(M)/(h*c),B=M/me;
        o<<"mass_solar="<<mass<<"\n"; out(o,"S0",S);out(o,"B_e",B);
        for(A L:{A(1),A(100),3*ln(S)/2}){
            A bitsG=C*root(S*L,3)/ln(2),bitsE=C*root(sq(P)*sq(TV*B)*alpha*L/P,3)/ln(2);
            check(bitsG<bitsE && bitsE<S/ln(2),"budgets");
            o<<"L="<<L.str(12)<<" gravity_bits="<<bitsG.str(22)<<" photon_bits="<<bitsE.str(22)<<"\n";
        }
        for(string a:{"0","0.5","0.9","0.99","0.998","0.999999","1"}){
            A chi(a), f=(1+root(1-sq(chi),2))/2;
            A goal=f*S,L=powi(f,3)*sq(S)/powi(C,3);
            // At L or below, bound the charged channel by a velocity mesh.
            A D=1+96*powi(B,7)*root(alpha*L/P,2);
            A eta=(B*ln(1+2*powi(D,3))+A(10)/3)/goal;
            check(eta<A("1.5e-14"),"joint correction");
            A joint=powi(1-eta,3)*L;
            check(A("0.9999999999999")*L<joint,"joint clock");
            o<<"chi="<<a<<" f="<<f.str(12)<<" target_bits="<<(goal/ln(2)).str(17)
             <<" L_gravity="<<L.str(18)<<" eta="<<eta.str(12)<<" L_joint="<<joint.str(18)<<"\n";
        }
    }
}
int main(int argc,char**argv){
    check(argc==2,"bits");bits=stol(argv[1]);check(bits==256 || bits==512,"precision");
    cout<<"Arb FLINT "<<flint_version<<" prec="<<bits<<" threads=2\n";
    string results[4];long speeds[4]={1,3,6,8};
    auto worker=[&](int t){for(int i=t;i<4;i+=2)results[i]=speed(speeds[i]);flint_cleanup();};
    thread a(worker,0),b(worker,1);a.join();b.join();
    constants(cout);for(auto&s:results)cout<<s;astro(cout);
    struct rusage ru;check(getrusage(RUSAGE_SELF,&ru)==0,"memory");
#ifdef __APPLE__
    long kib=ru.ru_maxrss/1024;
#else
    long kib=ru.ru_maxrss;
#endif
    check(kib<7000000,"rss");cout<<"peak_kib="<<kib<<"\nPASS\n";
    flint_cleanup_master();
}
