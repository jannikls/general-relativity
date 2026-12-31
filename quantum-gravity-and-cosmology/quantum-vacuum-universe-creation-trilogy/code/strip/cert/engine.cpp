#include <grproof/v5/validated_kernel.hpp>
#include <grproof/v5/assumption_ledger.hpp>
#include <iostream>

using namespace grproof;
using namespace grproof::v5;
using std::string;

Arb sq(Arb a) { return a*a; }
Arb exp_ball(Arb a) {
    Arb y;
    arb_exp(y.v,a.v,precision);
    require(y.finite(),"exp");
    return y;
}
Arb log_two() {
    Arb x;
    arb_const_log2(x.v,precision);
    return x;
}

void profile(Ledger &L) {
    // Quintic. Directly integrate the beta moments by integration by parts.
    auto moment=[](int n) {
        Arb m=2;
        for (int j=1; j<=n; ++j) m=m*(2*j)/(2*j+1);
        return m;
    };
    Arb N=moment(10), d1=100*(moment(8)-moment(9))/N;
    // p''=10(1-u²)^3(9u²-1)/sqrt(N).
    Arb d2=100*(64*moment(6)-144*moment(7)+81*moment(8))/N;
    Arb l1=sq(moment(5))/N, m2=(moment(10)-moment(11))/N;
    Arb B=Arb(11913079)/7759752-log_two(), H=0;
    for (int j=1; j<=10; ++j) H=H+Arb(1)/j;
    Arb flat=d2/(12*sq(pi())), Q=d2/24+d1/2+B+1+l1/pi();
    L.ball("norm_square",N);
    L.ball("variance",m2);
    L.ball("leading_weight",d2/24);
    L.ball("second_weight",d1/2);
    L.ball("log_weight",B);
    L.ball("commutator_weight",l1/pi());
    L.ball("unit_envelope",Q);
    L.ball("flat_weight",flat);
    L.lt("log_sign",log_two(),H/2);
    L.lt("log_positive",0,B);
    L.lt("log_gain",B,d1/4+log_two());
    L.lt("flat_positive",0,flat);
    L.reject("log_wrong_sign","finite part sign",[&]{require(H/2<log_two(),"finite part sign");});
}

Arb optics(Ledger &L) {
    Arb b=Arb(8)/3, a=Arb(3)/2;
    Arb mass=b-b+b/3, dir=1/b, budget=a-2*dir, linear=budget/(8*pi()*mass);
    L.ball("duration",b);
    L.ball("linear_mass",mass);
    L.ball("linear_derivative_energy",dir);
    L.ball("linear_budget",budget);
    L.ball("linear_integral_floor",budget/(8*pi()));
    L.ball("linear_sup_floor",linear);
    L.lt("launch",a,sqrt(Arb(3)));
    L.lt("linear_surplus",0,budget);
    L.reject("drop_weight","missing factor",[&]{require(budget/(8*pi()*b)>linear,"missing factor");});
    // f=(1-s/b)(1-c s/b).
    Arb c=(13-sqrt(Arb(94)))/5;
    Arb m=b*(Arb(1)/3-c/6+sq(c)/30), e=(1+sq(c)/3)/b;
    Arb improved=(a-2*e)/(8*pi()*m);
    L.ball("polynomial_c",c);
    L.ball("polynomial_mass",m);
    L.ball("polynomial_derivative_energy",e);
    L.ball("polynomial_sup_floor",improved);
    L.lt("polynomial_positive",0,c);
    L.lt("polynomial_monotone",c,1);
    L.lt("polynomial_gain",linear,improved);
    // Certified bracket for the Robin parameter. No reliance on a floating root finder.
    Arb lo("0.71812801805795155550"), hi("0.71812801805795155551");
    auto residual=[&](Arb x) { return (3-4*x)*exp_ball(2*b*x)-(3+4*x); };
    Arb low=sq(lo)/(4*pi()), high=sq(hi)/(4*pi());
    L.ball("robin_lower",lo);
    L.ball("robin_upper",hi);
    L.ball("optimal_floor_lower",low);
    L.ball("optimal_floor_upper",high);
    L.lt("robin_order",lo,hi);
    L.lt("robin_left",0,residual(lo));
    L.lt("robin_right",residual(hi),0);
    L.lt("optimal_gain",improved,low);
    L.lt("optimal_lower",Arb("0.04103872678484903347"),low);
    L.lt("optimal_upper",high,Arb("0.04103872678484903348"));
    L.reject("excessive_gain","root too small",[&]{require(residual(hi)>0,"root too small");});
    return linear;
}

void scales(Ledger &L, Arb linear) {
    Arb lambda=Arb(1)/1024, eps=1/power(Arb(2),40);
    Arb old=linear*power(lambda,8), fourth=linear*power(lambda,4);
    Arb second=linear*sq(lambda)/(1+10*log_two()), clean=linear*sq(lambda);
    Arb flat=Arb(95)/(12*sq(pi())), width=sqrt(sqrt(flat/linear));
    L.ball("epsilon",eps);
    L.ball("lambda",lambda);
    L.ball("species_length",sqrt(eps));
    L.ball("scale_eighth_comparator",old);
    L.ball("scale_fourth",fourth);
    L.ball("scale_second_log",second);
    L.ball("scale_second_clean",clean);
    L.ball("quarter_clean_limit",sq(linear));
    L.ball("quarter_log_limit",power(linear,4));
    L.ball("flat_width_multiplier",width);
    L.lt("scale_species_smaller",sqrt(eps),lambda);
    L.lt("eighth_weaker",old,fourth);
    L.lt("fourth_weaker",fourth,second);
    L.lt("fourth_allows",fourth,eps);
    L.lt("second_forbids",eps,second);
    L.lt("log_free_gain",second,clean);
    L.lt("quarter_clean_exclusion",eps,sq(linear));
    L.lt("quarter_log_exclusion",eps,power(linear,4));
    L.lt("log_weakening",linear*power(lambda,3),second);
    L.lt("flat_lower",2,width);
    L.lt("flat_upper",width,3);
    L.reject("fourth_excludes","insufficient comparison",[&]{
        require(eps<fourth,"insufficient comparison");
    });

    Arb T=sqrt(lambda), sum=0;
    for (unsigned j=0; j<=6; ++j) {
        Arb d=power(Arb(2),j)*lambda;
        sum=sum+1/(lambda*d);
    }
    Arb logloss=(1+10*log_two())/lambda;
    L.ball("T",T);
    L.ball("sum_far",sum);
    L.ball("diagonal",1/sq(lambda));
    L.ball("leading",1/power(T,4));
    L.ball("log_loss",logloss);
    L.ball("d6",power(Arb(2),6)*lambda);
    L.ball("sample_diameter",2*T);
    L.lt("penultimate_below_endpoint",power(Arb(2),5)*lambda,2*T);
    L.lt("dyadic_cost",sum,2/sq(lambda));
    L.lt("log_cost",logloss,1/sq(lambda));
    L.lt("unit_piece_total",1/sq(lambda)+sum+logloss,4/sq(lambda));
    L.reject("only_first_annulus","positive tail",[&]{
        require(sum<1/sq(lambda),"positive tail");
    });
}

// Integral from a to 1 of x/sqrt(4−scale²+scale² x^6).
Arb reach(Arb a, Arb scale) {
    kernel::Analytic f;
    using Op = kernel::Analytic::Op;
    size_t u=f.append(Op::multiply,0,0);
    size_t v=f.append(Op::multiply,u,f.append(Op::multiply,u,u));
    size_t w=f.append(Op::multiply,f.constant(sq(scale)),v);
    size_t z=f.append(Op::sqrt,f.append(Op::add,f.constant(4-sq(scale)),w));
    f.append(Op::quotient,0,z);
    auto I=kernel::integrate(f,a,1,precision-48);
    require(I.value.im().contains_zero() && I.analytic_boxes>0 &&
            arb_rel_accuracy_bits(I.value.re().v)>precision-72,"core quadrature");
    return I.value.re();
}

void centered(Ledger &L) {
    Arb ell=Arb(1)/2048, J=reach(0,ell), B0=Arb(1)/5, d=Arb(1)/40;
    Arb bound=J+2*d, slope=2*exp_ball(Arb(4)/3), gradient=slope/(512*d);
    Arb compactness=13*sq(bound)/3, ADM=Arb(1)/4096;
    Arb mass=ell*bound*compactness;
    L.ball("J",J);
    L.ball("subthreshold_span",J-B0);
    L.ball("subthreshold_outer_y",bound);
    L.ball("subthreshold_slope",slope);
    L.ball("subthreshold_gradient",gradient);
    L.ball("subthreshold_compactness",compactness);
    L.ball("subthreshold_mass",mass);
    L.ball("subthreshold_ADM_margin",ADM-mass);
    L.lt("J_lower",Arb("0.25000000558793566"),J);
    L.lt("J_upper",J,Arb("0.25000000558793567"));
    L.lt("J_nondegenerate",B0,J);
    L.lt("L_increasing",3*sq(ell),4);
    L.lt("collar_step",slope,8);
    L.lt("collar_gradient",gradient,Arb(5)/8);
    L.lt("collar_density",12+sq(gradient),13);
    L.lt("collar_compactness",compactness,1);
    L.lt("pulse_compactness",ADM,compactness);
    L.lt("mass_available",mass,ADM);
    L.reject("immediate_trap","insufficient compactness",[&]{
        require(1<compactness,"insufficient compactness");
    });
    // First-contact scale a at B=1/5. For larger B the contact is at smaller a.
    Arb low=Arb(4472)/10000, high=Arb(4473)/10000;
    L.lt("contact_lower",B0,reach(low,ell));
    L.lt("contact_upper",reach(high,ell),B0);
    L.lt("contact_nonempty",0,low);
    L.lt("contact_before_singularity",0,J-B0);
    L.reject("early_protected","below threshold",[&]{
        require(J<B0,"below threshold");
    });

    // Unit normal affine launch on the original R2 data. q is the weighted
    // quantum stress floor after multiplying by G and dropping classical NEC.
    Arb v=sqrt(1-compactness), rim=1+2*B0;
    L.ball("min_inward_speed_bound",v);
    L.ball("weighted_ricci_floor",2*v);
    L.ball("weighted_stress_floor",v/(4*pi()));
    L.ball("core_ricci_floor",2);
    L.ball("core_stress_floor",1/(4*pi()));
    L.ball("rim_ricci_floor",2*rim);
    L.ball("rim_stress_floor",rim/(4*pi()));
    L.lt("whole_initial_slice",Arb(78)/100,v);
    L.lt("core_cost_stronger",v,1);
    L.lt("rim_cost_stronger",1,rim);
    L.reject("zero_final_turn","strict reversal",[&]{
        Arb vf=0;
        require(2*(vf+rim)>2*rim,"strict reversal");
    });
}

void controls(Ledger &L) {
    Arb C=2*sqrt(Arb(3)), vi=-C, vf=C/2;
    L.ball("background_vi",vi);
    L.ball("background_vf",vf);
    L.ball("background_floor",-2*vi);
    L.ball("background_reversal",2*(vf-vi));
    L.lt("background_turn",-2*vi,2*(vf-vi));
    // Early flat rise, T=4, M=1. Cauchy-Schwarz gives J>=1.
    L.ball("background_early_stress_lower",C/4);
    L.lt("background_mismatch",0,C/4);
    L.reject("background_coupled","early NEC mismatch",[&]{
        require(C/4<0,"early NEC mismatch");
    });
    Arb Ng=90*pi()/128, dmin=sqrt(Arb(3))*(1-4*exp_ball(Arb(1)/4)/27)/(8*pi());
    auto X=[](Arb y) {
        return 256*(1+sqrt(1-Arb(1)/128-(Arb(3)/4-Arb(1)/128)/power(y,6)));
    };
    Arb Xb=X(1), X2=X(2), deficit=(X2-Xb)/(16*pi()*sqrt(Arb(512)));
    Arb w=(sqrt((X2-96)/384)-sqrt(Arb(3))/2)/2;
    L.ball("d_min",dmin);
    L.ball("bounce_Ng",Ng);
    L.ball("bounce_Xb",Xb);
    L.ball("bounce_X2",X2);
    L.ball("bounce_deficit_lower",deficit);
    L.ball("bounce_w_lower",w);
    L.ball("bounce_floor_lower",2*w);
    L.ball("bounce_reversal_lower",4*w);
    L.lt("bounce_reversal_positive",0,w);
    L.lt("bounce_deficit_comparison",dmin,deficit);
    L.lt("bounce_species",180*pi(),Ng*Xb);
    L.lt("bounce_upper_root",X2,512);
    L.reject("bounce_low","high species curvature",[&]{
        require(Ng*Xb<180*pi(),"high species curvature");
    });
}

Ledger compute() {
    Ledger L;
    profile(L);
    auto linear=optics(L);
    scales(L,linear);
    centered(L);
    controls(L);
    return L;
}

int main() {
    try {
        flint_set_num_threads(1);
        Precision p(256);
        auto coarse=compute();
        string a=coarse.record(nullptr);
        Precision r(512);
        auto fine=compute();
        std::cout << "[" << a << ",\n" << fine.record(&coarse) << "]\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 2;
    }
    flint_cleanup();
}
