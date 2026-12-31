// Compile against the unchanged low-frequency cover.cpp. This evaluates the
// actual co-rotating bulk on a one-level spin-1 trial state, no angular bound.
#define main archived_checker
#include "cover.cpp"
#undef main
int main(int argc,char **argv){
    if(argc!=2)return 2;
    if(string(argv[1])!="256"&&string(argv[1])!="512")return 2;
    prec=string(argv[1])=="256"?256:512;
    half=rat(1,2);quarter=rat(1,4);sixteenth=rat(1,16);
    B x(65536),q=rat(1,256),D=1-q,kappa=rat(1,1L<<50),omega=rat(499,1000);
    Cert c(2,{T(1/(D*x)),T(D),T(kappa*x)});
    T a2=c.a2,w=c.a*omega, e=8*(3+(9+16*c.q).root()).inv(),m1=(2*c.q*e-1-c.q)*c.D.inv();
    T theta=-2*w-(3+m1)*w*half+sq(w)*rat(3,5);
    T charge=-c.nh+c.q*w*c.D.inv();
    T lag=rat(3,5)*a2*c.lagP, H1=rat(3,5)*a2*c.P;
    T H0=c.f*c.gl,mu=sq(c.Z)*c.ma+H1*c.U;
    T coeff=c.fac*(c.Z*c.gz+H1*c.b);
    T R=c.Rx*x;
    T drift=c.g0+H1*c.V+lag;
    T cross=2*w*x*(c.f*(c.rho-1)+H0+H1);
    T bulk=drift+mu*theta+coeff*charge+cross-(H0+H1)*R*sq(omega);
    T A=drift-c.nh*coeff;
    T L=c.a*((-2-(3+m1)*half)*mu+c.q*coeff*c.D.inv()+2*x*(c.f*(c.rho-1)+H0+H1));
    T C=rat(3,5)*a2*mu-(H0+H1)*R;
    if(!A.pos()||!(-C).pos())return 4;
    T root=2*A*((sq(L)-4*A*C).root()-L).inv();
    T horizon=c.a*(1+c.D+2*kappa.root()).inv();
    printf("FLINT=%s precision=%ld q=1/256 kappa=2^-50 x=65536 omega=499/1000 m=1 l=1 spin=1\n",FLINT_VERSION,(long)prec);
    auto show=[](const char*key,const T&a){printf("%s ",key);arb_printn(a.range().t,28,0);puts("");};
    show("theta",theta);show("Qnu",charge);show("mu",mu);show("charge_coeff",coeff);
    show("drift",drift);show("cross",cross);show("scaled_bulk",bulk);
    show("constant",A);show("linear",L);show("quadratic",C);
    show("trial_root",root);show("horizon",horizon);
    if(!(omega-root).pos()||!(horizon-omega).pos())return 5;
    if(!(-bulk-rat(1,10)).pos())return 3;
    puts("PASS negative below -1/10");
}
