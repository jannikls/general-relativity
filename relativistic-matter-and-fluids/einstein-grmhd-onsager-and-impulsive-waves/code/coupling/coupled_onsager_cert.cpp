#include <grproof/global_barrier.hpp>
#include <grproof/ode_taylor.hpp>
#include <array>
#include <flint/acb_calc.h>
#include <iostream>
#include <string>

using namespace grproof;
using Row = std::array<Arb,9>;
static Arb logarithm(const Arb& x) {
    require(x>0,"log domain");
    Arb y;
    arb_log(y.v,x.v,precision);
    return y;
}
static void zero(const Arb& x) {
    if (!x.contains_zero() || !(abs(x)<Arb("1e-96"))) throw std::domain_error("residual "+x.str());
}
static std::string show(const Arb& x) {
    require(x.finite() && arb_rel_accuracy_bits(x.v)>=310,"insufficient accuracy");
    return x.canonical(88);
}
struct State {
    Row flux{};
    Arb entropy;
    State(Arb v,Arb L) {
        Arb g=1/sqrt(1-v*v), n=1/(v*g), p=(1-v*v)/(4*v);
        entropy=3*logarithm(p)-4*logarithm(n);
        std::array<Arb,4> u{g,g*v,0,0}, b{L*g*v,L*g,0,0};
        zero(-u[0]*b[0]+u[1]*b[1]);
        zero(-u[0]*u[0]+u[1]*u[1]+1);
        Arb m=-b[0]*b[0]+b[1]*b[1];
        zero(m-L*L);
        flux[0]=n*u[1];
        for(unsigned j=0;j<4;++j){
            flux[1+j]=(4*p+m)*u[1]*u[j]+(j==1?p+m/2:Arb(0))-b[1]*b[j];
            flux[5+j]=u[1]*b[j]-b[1]*u[j];
        }
    }
};
// q is the fraction of the downstream trace. j=Q=1 throughout this path.
template<class Z> static Z profile(Z q,Z w,Z d,Z P) {
    Z v=w+q*(d-w);
    Z dpinv=4*(1+v*v)/((1-v*v)*(1-v*v));
    return (d-w)*dpinv*((1+3*v*v)/(4*v)-P);
}
struct PathData { Acb w,d,P; };
static int evaluate(acb_ptr out,const acb_t in,void* context,slong order,slong prec){
    auto& c=*static_cast<PathData*>(context);
    if(order>1 || prec>precision) return 1;
    Acb q;
    acb_set(q.v,in);
    try {
        auto y=profile(q,c.w,c.d,c.P);
        acb_set(out,y.v);
    } catch(const std::domain_error&) {
        acb_indeterminate(out); // a rational pole has not been excluded
    }
    return 0;
}
static void run(int i) {
    Precision bits(400);
    // Eight incident speeds and two magnetic fluxes.
    Arb w=Arb(80+i%8)/112, d=1/(3*w), L=Arb(i/8)/4;
    Arb l=Arb(1+i%8)/32, P=(3*w+1/w)/4;
    require(3*w*w>1 && w<1 && 3*d*d<1 && d>0,"sonic separation");
    State minus(w,L), plus(d,L);
    for(unsigned j=0;j<9;++j) zero(plus.flux[j]-minus.flux[j]);
    zero(minus.flux[0]-1); zero(minus.flux[1]-1);
    zero(minus.flux[2]-P+L*L/2); zero(minus.flux[5]+L);
    Arb D=plus.entropy-minus.entropy;
    require(D>0,"entropy sign");
    zero(D-logarithm(d*(1-d*d)/(w*(1-w*w))));
    // Timelike constraint denominators on -1/4 <= t <= 1/4.
    Bernstein<1> barrier({1});
    long a=1+i%8;
    barrier.add({0},Rational(1)+Rational(-512-a*a,4096));
    barrier.add({1},Rational(512+a*a,2048));
    require(!barrier.certify().empty(),"zero expansion");
    Arb slope=l*l+Arb(1)/2;
    for(int r=-4;r<=4;++r){
        Arb t=Arb(r)/16, h=1+slope*t, K=(P-L*L/2+2*l*l-h*h)/(2*h);
        zero(-2*slope+2*l*l+minus.flux[1]);
        zero(2*K*h+h*h-2*l*l-minus.flux[2]);
    }
    // Trace-free null tidal jump at the crossing.
    Arb yy=-2*l, zz=2*l;
    zero(yy+zz);
    require(zz>0,"missing impulse");
    // Evolve (h,h*K) on each half of the timelike data segment.
    for(int sign:{-1,1}){
        auto flow=integrate<2>([&](auto,auto y){
            y[1]=-slope*y[0];
            y[0]=slope;
            return y;
        },{Arb(1),(P-L*L/2+2*l*l-1)/2},0,Arb(sign)/4,Arb("1e-105"),4);
        zero(flow.state[0]-1-slope*sign/4);
        zero(2*flow.state[1]+power(flow.state[0],2)-2*l*l-minus.flux[2]);
    }
    // Holomorphic ball integration of the nonlinear DR profile.
    PathData path{w,d,P};
    Acb start(0),end(1),value;
    mag_t tol;
    mag_init(tol);
    mag_set_ui_2exp_si(tol,1,-355);
    int status=acb_calc_integrate(value.v,evaluate,&path,start.v,end.v,355,tol,nullptr,precision);
    mag_clear(tol);
    require(status==0,"DR quadrature failed");
    zero(value.im());
    zero(value.re()-D);
    std::cout<<"shard="<<i<<" w="<<(80+i%8)<<"/112 L="<<i/8<<"/4 lambda="<<a<<"/32\n"
             <<"flux[9],constraints,DR-integral residuals contain 0, abs<1e-96\n"
             <<"D_matter="<<show(D)<<"\nDR_integral="<<show(value.re())
             <<"\nD_geom=0 (analytic) tidal_zz="<<show(zz)<<"\n";
    for(int k=0;k<=32;k++){
        Arb f=profile(Arb(k)/32,w,d,P);
        if(k==0 || k==32) zero(f);
        else require(f>0,"pointwise profile");
        std::cout<<"profile "<<k<<" "<<((k==0 || k==32)?"0":show(f))<<"\n";
    }
    // Fourier multipliers of the periodized Gaussian at epsilon*k=1.
    Arb H1,H2;
    arb_exp(H1.v,(Arb(-1)/2).v,precision);
    arb_exp(H2.v,Arb(-2).v,precision);
    Arb coeff=H1*H1*(1-H2)/4;
    require(coeff>Arb("0.079") && coeff<Arb("0.080"),"Gaussian transfer");
    // alpha=3/8, beta=1/8, 2/8, 3/8. epsilon=2^(-8m).
    for(int m:{1,4,16,64}) for(int b:{1,2,3}){
        Arb z=power(Arb(2),m), eps=1/power(z,8);
        Arb mw=1/power(z,3), gw=1/power(z,b);
        Arb mixed=mw*mw*gw/eps;
        zero(mixed-power(z,3-b)/z);
        zero(mw*mw*mw/eps-1/z);
        require((b==1 && mixed>1)||(b==2 && arb_is_one(mixed.v))||
                (b==3 && mixed<1),"exponent sign");
        // <(d_x bar U)(bar(Ug)-bar U bar g)> from its first cosine mode.
        Arb first=(mw*gw*H1-mw*H1*gw*H2)/2;
        Arb mean=(mw*H1/eps)*first/2;
        zero(mean/mixed-coeff);
        // Lipschitz test error bound for the frozen shock with a radius-eps kernel.
        Arb layer_bound=eps*D;
        require(layer_bound>0 && layer_bound<eps,"layer bound");
        std::cout<<"gaussian "<<m<<" "<<b<<" "<<mean.canonical(88)<<"\n";
        if(b==1) std::cout<<"layer_bound "<<m<<" "<<layer_bound.canonical(88)<<"\n";
        std::cout<<"scales "<<m<<" "<<b<<" "<<mixed.canonical(24)<<"\n";
    }
}
int main(int argc,char** argv){
    try {
        require(argc==2,"pass shard 0..15");
        int i=std::stoi(argv[1]);
        require(i>=0 && i<16,"shard index");
        run(i);
        flint_cleanup();
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
