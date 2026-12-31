#include "ball.hpp"
// J_n = integral u^n exp(-u + 2 i x/u) du.  Start from J_{-1}, J_0.
B response(const B &x){
 acb_t z,w,nu,a,b,r; acb_init(z);acb_init(w);acb_init(nu);acb_init(a);acb_init(b);acb_init(r);
 arb_mul_si(acb_imagref(z),x.v,-2,prec);acb_sqrt(w,z,prec);acb_mul_2exp_si(w,w,1);
 acb_hypgeom_bessel_k(a,nu,w,prec);acb_mul_2exp_si(a,a,1);
 acb_one(nu);acb_hypgeom_bessel_k(b,nu,w,prec);acb_mul(b,b,w,prec);
 B out= -12/x;
 for(int n=1;n<=4;n++){
    acb_mul(r,z,a,prec);acb_addmul_ui(r,b,n,prec);
    if(n==2)arb_submul(out.v,x.v,acb_realref(r),prec);
    if(n==3)arb_add(out.v,out.v,acb_imagref(r),prec);
    if(n==4)arb_addmul(out.v,(B(1)/(2*x)).v,acb_realref(r),prec);
    acb_swap(a,b);acb_swap(b,r);
 }
 acb_clear(z);acb_clear(w);acb_clear(nu);acb_clear(a);acb_clear(b);acb_clear(r);
 require(out.ok(),"Bessel failure");return out;
}
B lg(const B&a){return log(a)/log(B(10));}
void certify(int bits){
 prec=bits;
 B m("2.435323e18"),as("2.10e-9"),g("106.75"),obs("8.7e-11"),ts("131.7"),td("1.6e13");
 B kap=B(28)*3/(79*384*sq(pi())), H=m*pi()*sqrt(as*B("0.036")/2),T=sqrt(sqrt(90*sq(m*H)/(sq(pi())*g)));
 B C=kap*cube(H)/(2*sq(pi())*g*cube(T)/45), r=ts/T, Cf=C*cube(r),Cd=C*cube(td/T);
 B S("1.21"),F("0.794"),Y=C*S*sq(r);
 // Cover [1/2,4] by intervals. Tail follows from the energy inequality and triangle inequality.
 int boxes=0;B fmax=0,smax=0;
 for(int j=5000;j<40000;j++){
   B x=hull(B(j)/10000,B(j+1)/10000), s=sin(x),c=cos(x);
   B f=s*s/x-s*c, v=s*s-sq(s/x-c);
   require(abs(f)<F && abs(v)<B("1.0625"),"kernel");
   fmax=mx(fmax,abs(f).upper());smax=mx(smax,abs(v).upper());++boxes;
 }
 require(B(1)+B(1)/16<S && B(3)/4<F,"tail");
 // pointwise and spectral bounds, piecewise-linear interpolation, |f''| <= 96 S/x.
 B top=B(1)/8,plus=B(1)/24,minus=plus, plusLo=0,minusLo=0;
 B x=B(1)/2,y=response(x); int cells=0;
 for(int j=500;j<256000;){
    int step=j<16000?10:j<64000?40:200;
    if(j>=11000 && j<12500)step=1;
    j+=step;B z=B(j)/1000,v=response(z),h=z-x,err=12*S*h*h/x;
    B height=mx(abs(y),abs(v))+err;
    top=mx(top,height.upper());
    // convexity of positive part bounds integral by linear chord; integrate ordinary dx divided by left endpoint
    plus=plus+h/x*((mx(y,0)+mx(v,0))/2+err);
    minus=minus+h/x*((mx(-y,0)+mx(-v,0))/2+err);
    plusLo=plusLo+h/z*mx(0,(y+v)/2-err);
    minusLo=minusLo+h/z*mx(0,(-y-v)/2-err);
    x=z;y=v;cells++;
 }
 require((x-256).zero(),"coverage");
 // u rotated by -pi/4. The oscillatory remainder is bounded by exp(-sqrt(2x)) times polynomial.
 B L=2*sqrt(B(2)), tail=exp(-sqrt(2*x))*(2*x*cube(L)+6*sq(sq(L))+12*sq(L)*cube(L)/x);
 top=mx(top,(12/x+tail).upper());
 plus=plus+tail;minus=minus+12/x+tail; // remainder integral <= tail since dlog x and steep exp
 B test=response(B("11.69")), best=mx(plus,minus);
 cout<<"flint="<<flint_version<<" prec="<<prec<<" boxes="<<boxes<<" cells="<<cells<<"\n";
 auto show=[](string name,B a){cout<<name<<" "<<a.str(25)<<"\n";};
 show("smax_cells",smax);show("fmax_cells",fmax);
 show("kappa",kap);show("H",H);show("T",T);show("C",C);show("r",r);show("Cf",Cf);show("Cd",Cd);
 for(auto t:vector<pair<string,B>>{{"rough",Y},{"TVone",Cf*F},{"TVtwo",Cf*F*2},{"smooth_scale",Cf}}){
    show(t.first+"_Y",t.second);show(t.first+"_eta",t.second*B("7.04"));show(t.first+"_orders",lg(obs/t.second));
 }
 show("improved_rough_Y",C*sq(r)*B("1.0625"));
 show("improved_rough_orders",lg(obs/(C*sq(r)*B("1.0625"))));
 show("unimodal_Y",(F+B("0.5"))*Cf);
 show("unimodal_orders",lg(obs/((F+B("0.5"))*Cf)));
 show("response_11.69",test);show("Y_at_11.69",Cd*abs(test));show("sup_upper",top);
 show("tail_osc",tail);show("pos_upper",plus);show("neg_upper",minus);show("pos_lower",plusLo);show("neg_lower",minusLo);
 require(1 < sqrt(2*x)/2-1 && tail<B("0.000002"),"tail decay");
 show("single_Y_upper",Cd*top);show("single_eta_upper",Cd*top*B("7.04"));
 show("one_sign_Y_upper",Cd*best);show("arbitrary_sign_Y_upper",Cd*(plus+minus));show("arbitrary_sign_Y_lower_opt",Cd*(plusLo+minusLo));
 B A=B("6e-10")*B("410.7")*1264*sq(pi())/7*cube(B("2.99792458e10")/B("1e7"));
 show("GKS14_at_1e7",A);show("GKS16_at_1e4",A*B("1e-6")*cube(1000/(2*pi())));
 show("GKS16_from_printed_14",B("1e-5")*cube(1000/(2*pi())));
 require(B("1.8e-19")<Cd*abs(test) && Cd*top<B("1.84e-19") && Cd*best<B("1.8e-19"),"seesaw");
 require(Y<B("2.03e-39") && Cf*F*2<B("6.04e-53"),"freeze");
 // Finite response. Broken-phase approximation on [90,159] GeV.
 B rate("0.858"),lambda("2.588e-48"),hi=159,lo=90;
 auto hazard=[&](B t){return lambda*exp(rate*t)/sq(t);};
 require(B(1000)<hazard(158),"memory");
 B U=sq(sq(hi))*(rate/exp(B(1))+hazard(lo))/cube(ts);
 B cap=2*F*U;
 show("hazard158",hazard(158));show("hazard90",hazard(90));show("weight_height_upper",U);
 show("window_unit_line_Y",Cf*cap);show("window_unit_line_eta",Cf*cap*B("7.04"));
 show("window_unit_line_orders",lg(obs/(Cf*cap)));
 B broad=Cf*(B(1)/3+cap*log(1/r));
 show("window_bounded_Y",broad);show("window_bounded_eta",broad*B("7.04"));show("window_bounded_orders",lg(obs/broad));
 show("memory_eta_if_initial_le_one",exp(B(-1000)));
 require(cap<150 && broad<B("2e-49"),"response bounds");
 cout<<"PASS\n";
}
int main(int argc,char**argv){certify(atoi(argv[1]));}
