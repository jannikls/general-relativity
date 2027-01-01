#include <flint/arb.h>
#include <flint/flint.h>
#include <thread>
#include <vector>
#include <sstream>
#include <iostream>
#include <string>
#include <stdexcept>
using namespace std;
thread_local long prec;
void check(bool b,const string& name){if(!b)throw runtime_error(name);}
struct A{
  arb_t z;
  A(long n=0){arb_init(z);arb_set_si(z,n);}
  A(const A& t){arb_init(z);arb_set(z,t.z);}
  ~A(){arb_clear(z);}
  A& operator=(const A& t){arb_set(z,t.z);return *this;}
  string str(int n)const{char* p=arb_get_str(z,n,0);string s=p;flint_free(p);return s;}
};
A dec(const char*s){A x;check(!arb_set_str(x.z,s,prec),s);return x;}
A pi(){A x;arb_const_pi(x.z,prec);return x;}
#define BINARY(op,fn) A operator op(const A&x,const A&y){A t;fn(t.z,x.z,y.z,prec);return t;}
BINARY(+,arb_add)
BINARY(-,arb_sub)
BINARY(*,arb_mul)
BINARY(/,arb_div)
bool operator<(const A&x,const A&y){return arb_lt(x.z,y.z);}
#define FUNC(name,fn) A name(const A&x){A y;fn(y.z,x.z,prec);return y;}
FUNC(rt,arb_sqrt)
FUNC(ln,arb_log)
FUNC(ex,arb_exp)
FUNC(acs,arb_acos)
FUNC(atn,arb_atan)
A powi(const A&x,unsigned n){A y;arb_pow_ui(y.z,x.z,n,prec);return y;}
A sq(const A&x){return x*x;}
A frac(const A&x,unsigned n,unsigned d){A y;arb_root_ui(y.z,powi(x,n).z,d,prec);return y;}
A rat(long a,long b){return A(a)/b;}
A hull(A x,A y){A z;arb_union(z.z,x.z,y.z,prec);return z;}
A box(const char*x,const char*e){return dec(x)+hull(-1,1)*dec(e);}
A mx(A x,A y){A z;arb_max(z.z,x.z,y.z,prec);return z;}
A mn(A x,A y){A z;arb_min(z.z,x.z,y.z,prec);return z;}
thread_local ostringstream output;
void show(string name,A x,bool wide=false){
  check(arb_is_finite(x.z),name+" finite");
  if(!wide)check(arb_rel_accuracy_bits(x.z)>prec-60,name+" precision "+x.str(20));
  output<<name<<" "<<x.str(wide?12:(prec==256?53:118))<<"\n";
}
struct Inputs{
  A mp,H,W,Z,me,ainv,az,sw,GF,hc,hs,kg;
  Inputs(int i){
    auto d=[i](const char* c,const char* e){return i==2?box(c,e):dec(c);};
    A joule=dec("1.602176634e-10"),cl=299792458;
    hs=dec("6.62607015e-34")/(2*pi()*joule);hc=hs*cl;kg=joule/sq(cl);
    mp=rt(hs*powi(cl,5)/(joule*d("6.67430e-11","0.00015e-11")));
    H=d("125.13","0.11");W=d("80.3625",".0077");Z=d("91.1879",".0020");
    me=d(".00051099895069",".00000000000016");ainv=d("137.035999177",".000000021");
    az=d("127.951",".020");sw=d(".23122",".00006");GF=d("1.1663785e-5","0.0000006e-5");
    if(i==0){mp=dec("1.220890e19");H=dec("125.20");W=dec("80.3692");Z=dec("91.1880");
      me=dec(".00051099895");ainv=dec("137.035999");hc=dec("1.973269804e-16");
      hs=dec("6.582119569e-25");kg=dec("1.78266192e-27");}
  }
  A gz()const{return 4*pi()/((1-sw)*az);}
  A running(A mu)const{return 1/(1/gz()-41*ln(mu/Z)/(48*sq(pi())));}
  A eta(A g)const{return 41*g/(96*sq(pi()));}
  A chi(A g)const{return (1+g/gz())/2;}
  A rad(A q,A g)const{return rt(pi()/g)*q/mp;}
  A stiff(A q,A g)const{return powi(rad(q,g),3)*sq(mp)/(1-eta(g));}
  A coupling(A q)const{
    A g=hull(dec(".1"),dec(".3"));
    for(int j=0;j<90;j++){
      g=running(mp*rt(g/(2*pi()*q)));check(dec(".1")<g&&g<dec(".3"),"running invariant");
    }return g;
  }
  A K(A q)const{A g=coupling(q);return 16*stiff(q,g)/(9*q)*rt(4*chi(g)*rad(q,g))*frac(H/(2*rt(q)),3,2);}
  A edge(A k)const{
    A M=8*frac(rat(9,13),9,2)*sq(rat(4,13));
    auto target=[&](A g){return frac(81*M*sq(k)*sq(1-eta(g))/(1024*chi(g)),2,7)*g/pi()*frac(mp/H,6,7);};
    A g=hull(dec(".12"),dec(".25"));
    for(int j=0;j<96;j++){
      g=running(mp*rt(g/(2*pi()*target(g))));
      check(dec(".12")<g&&g<dec(".25"),"edge invariant");
    }return target(g);
  }
  void report(string key,bool wide)const{
    auto emit=[&](string l,A x){show(key+"."+l,x,wide);};
    A q=edge(1),g=coupling(q),r=rad(q,g),C=stiff(q,g),x=2*frac(rat(9,13),3,2);
    A d=x*rt(q)/H,L=16*C/(9*q*rat(4,13)),B=q/(2*sq(r));
    check(arb_overlaps((sq(L)*4*chi(g)*r).z,powi(d,3).z),"Kepler");
    check(arb_overlaps(K(q).z,(frac(rat(9,13),9,4)*rat(4,13)).z),"edge K");
    emit("Planck_GeV",mp);emit("vF_GeV",1/rt(rt(2)*GF));emit("gY2_Z",gz());
    emit("Qstar",q);emit("gY2",g);emit("eta",eta(g));emit("chi",chi(g));emit("r_m",r*hc);
    emit("mass_kg",r*sq(mp)*kg);emit("d_m",d*hc);emit("ell_m",L*hc);
    emit("cross_s",pi()*L*hs);emit("d_over_piell",d/(pi()*L));emit("Eb_GeV",C/sq(L));
    emit("sqrt_flux_GeV",rt(B));emit("B_over_W2",B/sq(W));emit("B_over_H2",B/sq(H));
    emit("mW2_GeV2",sq(W));emit("mH2_GeV2",sq(H));emit("me2_GeV2",sq(me));
    emit("coronaH_m",rt(q/2)*hc/H);emit("coronaW_m",rt(q/2)*hc/W);
    emit("slope_G",9*q*rat(4,13)/(4*pi()*sq(mp*r)));emit("Tkk_rho0_GeV2",0-9*q*rat(4,13)/(16*sq(pi()*r)));
    emit("slow_all",9*q*dec(".80268225"));emit("area_bits",pi()*sq(r*mp)/ln(2));
    emit("GW_to_EM",rat(12,5)*4*chi(g)*r/d/(g*ainv/(4*pi())));
    emit("lifetime_merger_s",sq(L)/(8*(g*ainv/(4*pi()))*r)*hs);
    emit("ell_running_over_fixed",frac(gz()/g,3,2)/(1-eta(g)));
    emit("monopole_B_per_Q",pi()*sq(dec("1e17")/mp));
    emit("monopole_B_q700k",700000*pi()*sq(dec("1e17")/mp));
    emit("BH6_B_q100_EM",100*9*pi()*ainv/6);
    emit("BH6_B_q100_Y",100*36*sq(pi())/(6*coupling(6)));
    A Hodd=running(H)*sq(mp/H)/(2*pi()),Qh=hull(dec("1e32"),dec("3e32"));
    for(int i=0;i<10;i++){
      A z=running(H*rt(1-1/(Qh+1)))*sq(mp/H)/(2*pi());
      Qh=(z+rt(z*z+4*z))/2;check(dec("1e32")<Qh&&Qh<dec("3e32"),"H invariant");
    }
    emit("H_even_BF",Qh);emit("H_odd_BF",Hodd);
    emit("H_cross_year",pi()*16*stiff(Qh,coupling(Qh))/(9*Qh)*hs/31560000);
    A qw=2*sq(mp/W)/az;qw=(qw+rt(qw*qw-2*qw))/2;
    emit("W_BF",qw);emit("me_rW",me*rad(qw,4*pi()/ainv));
    emit("W_supp_proxy",2*me*rad(qw,4*pi()/ainv)*ln(300*qw));
    A qe=2*sq(mp/me)/ainv, re=rad(qe,4*pi()/ainv);
    emit("EH_Q",qe);emit("EH_r_m",re*hc);emit("EH_me_r",me*re);
    emit("EH_Msolar",re*sq(mp)*kg/dec("1.98841e30"));emit("DH_ratio",ainv*sq(me/mp)/2);
    A test=dec("1e10");emit("B10_over_me2",test/(2*sq(me*rad(test,coupling(test)))));
    if(!wide){
      for(auto k:{"0.1","0.25","0.3","0.5","2"})emit(string("Q_k")+k,edge(dec(k)));
      A qage=hull(dec("1e28"),dec("2e29"));
      for(int j=0;j<95;j++){
        A y=coupling(qage);
        qage=rt(dec("4.35e17")*mp*9*(1-eta(y))*frac(y/pi(),3,2)/(16*pi()*hs));
        check(dec("1e28")<qage&&qage<dec("2e29"),"age");
      }
      emit("age_Q",qage);emit("age_r_m",rad(qage,coupling(qage))*hc);
    }
  }
};
A logZ(A b,int s){
  A r=ex(0-b),u=rt(r),z=0;
  for(int n=0;n<80;n++){z=z+ln(1+u);u=u*r;}
  return s*(z+hull(0,u/(1-r)));
}
void entropy(){
  auto bound=[](A b,int n,int s){return (b/n+logZ(b,s))/ln(2);};
  A slow=bound(dec("6.87458295862587"),16,4),sud=bound(dec("8.287827133597"),32,4);
  check(slow<dec(".80268225")&&sud<dec(".46448336"),"bits");
  show("slow",slow);show("sudden",sud);show("one_slow",bound(dec("5.44552177575"),16,2));
  show("one_sudden",bound(dec("6.87458295862587"),32,2));show("edge_slow",bound(dec("9.270034242177"),52,4));
  show("edge_sudden",bound(dec("10.66557894977"),104,4));
  A n=dec("162e12"),p=rat(3,200);
  A witness=(n*((0-p)*ln(p)-(1-p)*ln(1-p))-ln(n+1))/ln(2);
  show("witness.bits_lower",witness);check(dec("1.7e13")<witness,"witness");
  for(int i:{0,1,2,5,9,10}){
    A t=rat(i,10),th=acs(t),w=1-sq(2*th/pi()),z=(pi()-th)/(2*pi());
    // Hurwitz finite part from the two shifted spectra, plus the reference strip.
    A reg=2*(sq(z)-z+rat(1,6))+rat(1,24);
    check(arb_contains_zero((reg+w/8).z),"Bernoulli");
    if(i)show("weight."+to_string(i),w);
  }
  show("xstar",2*frac(rat(9,13),3,2));show("Mstar",8*frac(rat(9,13),9,2)*sq(rat(4,13)));
}
A trans(A z){A a=4*atn(ex(0-z))/pi();return a*(2-a);}
A ramp(A b,A D){return rt(mn(1,mx(0,(1-b)/D)));}
void continuous(int mode){
  auto show=[mode](string n,A x){::show((mode==2?"box.":mode==1?"PDG.":"")+n,x,mode==2);};
  const int N=768,V=256;
  Inputs m(mode);
  A qlo=dec("5.31e12"), qhi=dec("5.38e12"), big=dec("1e12");
  if(mode==2){qlo=dec("5.28e12");qhi=dec("5.40e12");}
  A D=1-sq(m.W/m.H),u=dec(".696");
  vector<A> upperB,lowerB,upperJ,lowerJ,action;
  for(int j=1;j<V;++j){
    A v=rat(j,V),t=1-sq(v),s=sq(v-rat(1,V));
    upperB.push_back(rt(1+3*sq(v))/powi(t,3));lowerB.push_back((1+s)/sq(1-s));
    upperJ.push_back(rt((1+3*sq(v))/t));lowerJ.push_back(rt(t));
  }
  check(A(1)<rat(27,64)*lowerB[160],"truncate");
  A part=0;
  for(int i=1;i<=N;i++){
    A z=rat(i,N),a=powi(z,3),b=powi(rat(i-1,N),3),F=0,G=0;
    for(int j=0;j<V-1;j++){
      if(a*upperB[j]<1)F=F+lowerJ[j]*ramp(a*upperB[j],D);
      if(i>3*N/4&&j<160)G=G+upperJ[j]*ramp(b*lowerB[j],D);
    }
    action.push_back(F/(V*z));
    if(i>3*N/4)part=part+trans(2*m.me*rt(qlo*u)/m.H*G/(V*rat(i-1,N)));
  }
  auto blocked=[&](A q,A low){
    A sum=0;
    for(auto mass:{m.me,dec(".1056583755"),dec("1.77693"),dec(".00216"),dec(".00470"),dec(".0935"),dec("1.273"),dec("4.183"),dec("172.6")}){
      A c=2*mass*rt(q*low)/m.H;
      for(auto& a:action)sum=sum+trans(c*a);
    }
    return sum/(9*N);
  };
  auto upow=[](A z){return frac(z,9,4);};
  A g=m.coupling(qlo),d=2*frac(u,3,2)*rt(qlo)/m.H;
  A y=rt(4*m.chi(g)*m.rad(qlo,g)/powi(d,3));
  A loss=(rat(12,100000)+24*d*y*ln(100000))/9;
  A low=upow(u)*(1-u+u*part/(9*N)-loss)-m.K(qlo);
  check(0<low&&rt(9*qlo)/m.stiff(qlo,g)<y,"existence");
  show("ramp.lower_margin",low);show("ramp.loss",loss);
  A K=m.K(qhi),b4=blocked(qhi,dec(".4")),b6=blocked(qhi,dec(".62")),b1=blocked(qhi,1);
  A bound0=upow(dec(".4")),bound1=upow(dec(".62"))*(1-dec(".62")*(1-b4));
  A bound2=upow(9/(13*(1-b6)))*4/13,bound3=frac(2,13,4)*b1;
  A z2=2*frac(A(2),3,2)*m.me*rt(qhi)/m.H*rat(2,5);
  A bound4=upow(2)*4*ex(0-z2);
  check(3<z2&&rat(1,8)*rt(rat(7,4))/powi(rat(3,4),3)<sq(m.W/m.H),"far");
  show("ramp.Khi",K);show("ramp.B04",b4);show("ramp.B062",b6);show("ramp.B1",b1);
  int k=0;
  for(auto a:{bound0,bound1,bound2,bound3,bound4}){
    check(a<K,"closure "+a.str(12));show("ramp.upper"+to_string(k++),a);
  }
  show("ramp.r_lower_m",m.hc*m.rad(qlo,g));show("ramp.r_upper_m",m.hc*m.rad(qhi,m.coupling(qhi)));
  A B=blocked(big,rat(1,10));show("load.B",B);
  check(B<dec(".06")&&upow(rat(1,10))<m.K(big),"load envelope");
  A LZ=logZ(9,4),limit=dec("9.5e12");
  auto bits=[&](A q,A cap){return 9*q*(9*cap/16+LZ)/ln(2);};
  A peak=0,allpeak=0;
  for(int j=0;j<18;j++){
    A q=big*(1+rat(j,4)),hi=q+big/4,req=m.K(q);
    A cap=1-rat(13,9)*frac(9*req/4,4,13)*frac(rat(94,100),9,13);
    A unloaded=1-dec(".94")*frac(req,4,9); // W <= 1, so u >= K^(4/9)
    A v=bits(hi,mx(cap,dec(".06")));peak=mx(peak,v);
    allpeak=mx(allpeak,bits(hi,mx(unloaded,dec(".06"))));
    check(v<limit,"load bin "+v.str(14));
  }
  show("load.bits_upper",peak);show("unloaded.bits_upper",allpeak);
  A qw=dec("4.5e12"),uw=rat(1,2),gw=m.coupling(qw);
  A dw=2*frac(uw,3,2)*rt(qw)/m.H;

  A lost=(rat(12,100000)+24*dw*(9*qw/(16*m.stiff(qw,gw)))*ln(100000))/9;
  check(m.K(qw)<upow(uw)*(1-uw-lost)&&dec(".48")<1-uw-lost,"code point");
  show("witness.empty_margin",upow(uw)*(1-uw-lost)-m.K(qw));
  show("witness.ceff_lower",1-uw-lost);
}
// Bound the transparent-channel integral by endpoint sums in h and theta.
// v=sin(theta), h*J*dv = sqrt(A*(1-v^2+4v^2*(1-X^2)/(1+v^2 X^2)^2)) dtheta.
void speed(){
  const int N=384;
  vector<A> s;
  for(int j=0;j<=N;j++){
    A v;
    if(j==N)v=1;
    else arb_sin_pi(v.z,rat(j,2*N).z,prec);
    s.push_back(sq(v));
  }
  auto geom=[](A h,A z){
    if(arb_is_zero(h.z))return 1-z;
    if(arb_is_one(z.z))return h;
    return (1-z+rt(sq(1-z)+4*sq(h)*z))/2;
  };
  A plus=0,minus=0;
  for(int i=1;i<=N;i++){
    A a=rat(i-1,N),b=rat(i,N),L=0,U=0;
    for(int j=1;j<=N;j++){
      A s0=s[j-1],s1=s[j];
      A x0=i==1?A(0):sq(a/geom(a,s0));
      A x1=j==N||i==N?A(1):sq(b/geom(b,s1));
      L=L+rt(geom(a,s1)*(1-s1+4*s0*(1-x1)/sq(1+s1*x1)));
      U=U+rt(geom(b,s0)*(1-s0+4*s1*(1-x0)/sq(1+s0*x0)));
    }
    plus=plus+sq(b/(b+dec(".430")*L*pi()/(2*N)));
    minus=minus+sq(a/(a+dec(".423")*U*pi()/(2*N)));
  }
  show("speed.upper_integral_at_430",plus/N);
  show("speed.lower_integral_at_423",minus/N);
  check(plus/N<rat(1,4)&&rat(1,4)<minus/N,"dipole time");
  for(auto a:{"0.465351770887","0.465351770888"}){
    A x=dec(a),val=rat(3,4)+x/(1+x)-2*x*ln(1+1/x);
    show(string("speed.chord.")+a,val);
    check(string(a).back()=='7' ? A(0)<val : val<A(0),"chord root");
  }
}
void worker(int p,string &s){
  prec=p;output<<"BEGIN "<<p<<"\n";
  speed();entropy();Inputs(0).report("Reference",false);Inputs(1).report("PDG",false);Inputs(2).report("box",true);
  continuous(0);continuous(1);continuous(2);output<<"END "<<p<<"\n";s=output.str();flint_cleanup();
}
int main(){
  string a,b;
  thread x(worker,256,ref(a)),y(worker,512,ref(b));x.join();y.join();
  cout<<"FLINT "<<flint_version<<"\n"<<a<<b;return 0;
}
