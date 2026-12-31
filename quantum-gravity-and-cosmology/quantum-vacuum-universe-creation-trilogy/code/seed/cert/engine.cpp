// Seed estimates. Real balls only. See CERT.md for the analytic bounds.
#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
slong prec;
std::string change;
void check(bool ok, const char* text) {
    if (!ok) throw std::runtime_error(text);
}
struct B {
    arb_t v;
    B(slong n = 0) { arb_init(v); arb_set_si(v,n); }
    B(const B& x) { arb_init(v); arb_set(v,x.v); }
    ~B() { arb_clear(v); }
    B& operator=(const B& x) { arb_set(v,x.v); return *this; }
};
B operator+(const B& x,const B& y) { B v; arb_add(v.v,x.v,y.v,prec); return v; }
B operator-(const B& x,const B& y) { B v; arb_sub(v.v,x.v,y.v,prec); return v; }
B operator*(const B& x,const B& y) { B v; arb_mul(v.v,x.v,y.v,prec); return v; }
B operator/(const B& x,const B& y) {
    check(!arb_contains_zero(y.v),"singular divisor");
    B v; arb_div(v.v,x.v,y.v,prec); return v;
}
bool operator<(const B& x,const B& y) { return arb_lt(x.v,y.v); }
B ln(const B& x) { B v; arb_log(v.v,x.v,prec); return v; }
B expb(const B& x) { B v; arb_exp(v.v,x.v,prec); return v; }
B root(const B& x) { B v; arb_sqrt(v.v,x.v,prec); return v; }
B powb(const B& x,unsigned n) { B v; arb_pow_ui(v.v,x.v,n,prec); return v; }
B pi() { B v; arb_const_pi(v.v,prec); return v; }

// Round only to propose the integer. Prove strict containment independently.
void row(const std::string& id,const B& x) {
    constexpr int bits=192;
    check(arb_is_finite(x.v),"nonfinite");
    B y,n;
    arb_mul_2exp_si(y.v,x.v,bits);
    fmpz_t z;
    fmpz_init(z);
    arf_get_fmpz(z,arb_midref(y.v),ARF_RND_NEAR);
    arb_set_fmpz(n.v,z);
    char* out=fmpz_get_str(nullptr,10,z);
    fmpz_clear(z);
    const std::string integer(out);
    flint_free(out);
    check(n-1<y && y<n+1,"enclosure");
    std::cout << id << '\t' << integer << '\t' << bits << '\n';
}

void optical() {
    B mu=B(1)/8;
    B inv=1/(1-mu);
    B lag=2*(ln(inv)+mu*inv), cap=B(change=="lag"?55:56)/100;
    check(lag<cap,"delay");
    row("tortoise_jacobian",inv);
    row("delay_offset",lag);
    B delta=(change=="tail"?0:1); // excess exponent over the borderline r^-1
    check(0<delta,"tail exponent");
    B tail=2/(delta*delta)+cap/delta;
    row("delay_integral",tail);
    B improve=B(1)/6;
    B flat3=-1+4*improve, flat4=B(1)/2-2*improve;
    check(flat3<0 && 0<flat4,"flat signs");
    row("flat_cubic",flat3); row("flat_quartic",flat4);
    row("flat_amplitude",flat4-flat3);
    B r=B(3)/2;
    B jac=1-mu/r, second=mu*jac/(r*r);
    B omitted=(change=="phase"?0:-2)*second/6;
    check(omitted<B(-1)/60,"optical connection");
    row("inverse_jacobian_sample",jac);
    row("inverse_second_sample",second);
    row("omitted_coefficient",omitted);
}

void exterior() {
    // Characteristic contraction on Q >= 1 in the exact exterior test.
    B h=B(1)/8;
    B potential_derivative=2+3*h*(2*expb(-1)+B(56)/100);
    check(potential_derivative<B(5)/2,"exterior potential");
    B kernel=(change=="width"?32:2)*h/4;
    check(kernel<1,"Volterra contraction");
    B dkernel=2*(B(5)/2)/(4*(1-h));
    B y=2/(1-kernel);
    B dy=(2*(2*ln(2)+B(56)/100)+dkernel*y)/(1-kernel);
    check(dy<8,"profile variation");
    B gap=1-2*y*kernel, slope=B(11)/12-2*y*h/4;
    B defect=gap*slope*h/(3*powb(B(3)/2,2));
    check(0<gap && 0<slope && B(1)/100<defect,"exterior defect");
    row("V_mass_constant",potential_derivative); row("kernel_bound",kernel);
    row("kernel_mass_bound",dkernel); row("wave_bound",y); row("wave_mass_bound",dy);
    row("profile_value_min",gap); row("profile_slope_min",slope);
    row("profile_defect_min",defect);
}

// Ordinary Taylor coefficients. Increase to 8 only for repeated Q derivatives.
constexpr int K=8;
struct J {
    std::array<B,K+1> x{};
    J()=default;
    explicit J(const B& a) { x[0]=a; }
    B& operator[](int i) { return x.at(i); }
    const B& operator[](int i) const { return x.at(i); }
};
J operator+(const J& a,const J& b) {
    J s;
    for (int j=0;j<=K;++j) s[j]=a[j]+b[j];
    return s;
}
J operator*(const J& a,const J& b) {
    J s;
    for (int j=0;j<=K;++j)
        for (int i=0;i<=j;++i) s[j]=s[j]+a[i]*b[j-i];
    return s;
}
J operator*(const B& a,const J& b) { return J(a)*b; }
J derivative(const J& a) {
    J s;
    for (int i=1;i<=K;++i) s[i-1]=i*a[i];
    return s;
}
J compose(const J& a,const J& b) {
    check(arb_is_zero(b[0].v),"jet origin");
    J s;
    for (int i=K;i>=0;--i) s=s*b+J(a[i]);
    return s;
}
J transport(J a,const J& lapse) {
    J d;
    for (int i=0;i<=K;++i) {
        d[i]=a[0];
        a=lapse*derivative(a);
    }
    return d;
}
J profile(const J& d,int p,const J& q) {
    J a;
    B fact=1;
    for (int j=0;j<=6;++j) {
        if (j>0) fact=fact*j;
        a[j]=d[j+p]/fact;
    }
    return compose(a,q);
}
B norm(const J& s) {
    B total=0, fact=1;
    for (int i=0;i<=6;++i) {
        if (i>0) fact=fact*i;
        check(0<s[i],"positive norm jet");
        total=total+(i+1)*(i+2)/2*powb(fact*s[i],2);
    }
    return 4*root(total);
}

void cartesian() {
    J z,b,F,I,Q,L,U;
    z[1]=1;
    const B inv=B(8)/7;
    for (int j=0;j<=K;++j) {
        b[j]=1;
        F[j]=j==0?B(1):B(1)/8;
        I[j]=powb(inv,j+1);
        if (j>0) {
            Q[j]=j==1?inv:powb(inv,j)/(8*j);
            L[j]=(B(2)/j+B(2)/7)*powb(inv,j);
        }
    }
    L[0]=B(56)/100;
    // U = 1 - sqrt(1 - 2z - z^2), solved at the origin.
    for (int j=1;j<=K;++j) U[j]=(2*z+z*z+U*U)[j]/2;
    J N=(J(1)+z)*compose(b,U);
    J angular=J(1)+2*N*N;
    J C=J(B(1)/3)+(B(1)/16)*z*b;
    J d=transport(b,F), w=transport(F*b*(L+J(2*ln(2))),F);
    J A=profile(d,0,Q), Ap=profile(d,1,Q), App=profile(d,2,Q);
    J T=profile(w,0,Q)+Ap*L, Tp=profile(w,1,Q)+App*L;
    J c=C*I*I, dm_c=b*I*I+4*b*C*I*I*I;
    J a=(B(1)/6)*I, dm_a=b*I*I;
    J b3=b*b*b, b4=b3*b;
    J single=b3*c*A*Ap+b4*a*A*A;
    J fixed=b3*(dm_c*A*Ap+c*(T*Ap+A*Tp))+b4*(dm_a*A*A+2*a*A*T);
    J logpart=2*b3*c*(Ap*Ap+A*App)+4*b4*a*A*Ap;
    B h=norm(angular*compose(single,U));
    B h0=norm(angular*compose(fixed,U));
    B h1=norm(angular*compose(logpart,U));
    B scale=4*root(4*pi()*inv);
    B lipschitz=scale*(h0+h1*(1+ln(2)));
    check(scale*h<188*powb(10,8) && h1<lipschitz
          && lipschitz<858*powb(10,change=="budget"?8:9),"H6 budget");
    row("H6_single",h); row("H6_mass_constant",h0);
    row("H6_mass_log",h1); row("H6_shell",scale);
    row("H6_L1_single",scale*h); row("H6_L1_mass",lipschitz);
}

void bootstrap() {
    B x=B(1)/(change=="large"?16:256);
    B x2=x*x, gap=1-2*x2/100;
    B g=expb(4*x2/3)/gap, br=B(16)/3+B(16)/100/gap;
    check(g<2 && br<6,"metric gains");
    B brr=16+B(2)*6, DH=B(6)*4/2, DHr=6+(brr+6)*4/2;
    B H=B(4)/32+DH*8*10*x2/3, Hr=B(8)/32+DHr*16*10*x2/3;
    check(H<B(1)/2 && Hr<B(1)/2,"transport improvement");
    row("g_upper",g); row("br_factor",br); row("brr_factor",brr);
    row("DH_factor",DH); row("DHr_factor",DHr);
    row("H_improved_ratio",H); row("Hr_improved_ratio",Hr);
}

void seed() {
    B V80=B(3)/4*powb(B(79)/80,2), V8=B(3)/4*powb(B(7)/8,2);
    B R=change=="radius"?1:3;
    B Hmin=root(B(20)/81)*(1-B(1)/162);
    B Hmax=root(B(25)/101)*(1-B(1)/202);
    check(B(48)/100<Hmin && Hmax<B(1)/2,"launch H");
    check(1<R*Hmin && 1<R*R*V80/3,"radius three");
    row("V80",V80); row("R80_cap",root(3/V80)); row("compactness_R3",R*R*V80/3);
    row("R3_mass_floor",R/2); row("R3_ball_mass",R*R*R*V80/6);
    row("Hc_min",Hmin); row("Hc_max",Hmax); row("ingoing_min_R3",R*Hmin-1);
    B gap=powb(B(3)/2,2)*V8-1;
    B exc=B(3)/8*root(B(3)/2)*ln(change=="slope"?5:10);
    check(B(9)/32<gap && 1<exc,"wall gap");
    row("V8",V8); row("wall_gap",gap); row("wall_excursion",exc);
    B after_drop=root(B(3)/2)*(ln(change=="cutoff"?20:80)-pi()/2);
    B joint=root(B(3)/2)*ln(80)-root(3)*pi()/2;
    check(root(2*pi())<after_drop && root(2*pi())<joint,"cutoff drop");
    row("field_after_drop",after_drop); row("field_saturation",root(2*pi()));
    B beta=root(B(101)/3)*expb(-60);
    B light=2*(1-beta), margin=(B(6)/7-beta)/(8*101*101)-beta;
    if (change=="light") margin=0-beta;
    check(B(3)/2<light && B(1)/100000<margin,"light gain");
    row("inverse_growth_upper",beta); row("light_lower",light);
    row("H0_light_margin",margin);
}
void coupled_tests() {
    // BREAKER.md: a uniform lower bound on the fourth variation coefficient.
    B m=B(288)/1000*expb(B(-25)/3);
    B gain=2*m/9-B(change=="edge"?4000000000000L:181)*expb(-40);
    check(B(6)*1203/40 < 181 && B(1)/100000<gain,"front derivative");
    B omitted=expb(-70)/30000000;
    check(B(1)/powb(10,38)<omitted,"coupled coefficient");
    row("front_enclosed_mass",m); row("front_rate",gain);
    row("front_defect",omitted);
    // SEED.md: no p_0 window, globally untrapped.
    B eta=expb(-29);
    B H=root((B(3)/4)/(3*powb(1-eta,2)-4*eta));
    B small=root(8*eta)*H;
    B force=(1-expb(B(-3)/2))/300-B(1)/1000;
    check(H<B(3)/5 && small<B(1)/1000 && B(1)/1000<force,"first fold");
    row("early_H_cap",H); row("early_P_cap",small); row("early_force",force);
    // SEED.md §5: extreme-curvature control. Z is checked for B=1 here.
    B s=expb(-60), R=2-s;
    B margin=R-2*root((1+s/400)/(1-s/5))*(1-s);
    check(s*B(79)/100<margin,"extreme distance");
    auto Z=[&](B t) {
        B y=R+t*s/100;
        return 2-3*s/2+s*s/4+t/100*(1-B(11)/12*(y*y+y*R+R*R));
    };
    B lo=Z(change=="bracket"?21:19), hi=Z(21);
    check(0<lo && hi<0,"extreme bracket");
    row("extreme_light_margin",margin); row("extreme_Z_lo",lo); row("extreme_Z_hi",hi);
}
} // namespace

int main(int argc,char** argv) {
    int result=0;
    try {
        check(argc==2 || argc==3,"arguments");
        const std::string bits(argv[1]);
        check(bits=="256" || bits=="512","precision");
        prec=bits=="256"?256:512;
        if (argc==3) change=argv[2];
        flint_set_num_threads(1);
        check(flint_get_num_threads()==1,"threads");
        std::cerr << "FLINT " << flint_version << " bits " << prec << " threads 1\n";
        optical(); exterior(); cartesian(); bootstrap(); seed(); coupled_tests();
        check(change.empty(),"control escaped");
    } catch (const std::exception& e) {
        std::cerr << "REJECT " << e.what() << '\n';
        result=2;
    }
    flint_cleanup();
    return result;
}
