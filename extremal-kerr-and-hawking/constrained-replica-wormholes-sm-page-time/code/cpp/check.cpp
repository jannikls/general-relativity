#include "common.hpp"
#include <fstream>
using std::string;
R read_ball(std::istream &in,const string &key){
  string label,a,b;
  require(bool(in>>label>>a>>b)&&key==label,"coverage");
  R l(a),u(b);
  require(!(u<l)&&u>0,"invalid ball");
  return hull(l,u);
}
R crossing(R k,R cost){
  require(k>0&&cost>0,"no crossing");
  auto time=[](R x,R a){return 1-sqrt(power(x/(x+a),3));};
  return hull(time(upper(k),lower(cost)),time(lower(k),upper(cost)));
}
void numeric(){
  std::ifstream in("input"+std::to_string(precision));
  auto read=[&](string key){return read_ball(in,key);};
  R K=read("GPY"),P1=read("P"),S1=read("S"),k1=read("beta"),page=read("page");
  require(K>R("0.76765")&&K<R("0.76767")&&magrad(K)<R("1e-25"),"GPY control");
  require(arb_overlaps(k1.v,(S1/(4*pi()*P1)).v)&&arb_overlaps(page.v,crossing(k1,1).v),"reference rates");
  require(page>R("0.5102618939875")&&page<R("0.5102618939885"),"reference rounding");
  R P,S;
  for(int s:{0,1,2,4}){
    R p,t;
    for(int l=s/2;l<=10;++l){
      string tag=std::to_string(s)+"_"+std::to_string(l)+"_";
      R pold=read(tag+"P"),sold=read(tag+"S");
      if(l<=7){
        R a=read(tag+"P_band"),b=read(tag+"S_band");
        for(string cut:{"IR","UV"}){
          a=a+hull(0,upper(read(tag+"P_"+cut)));
          b=b+hull(0,upper(read(tag+"S_"+cut)));
        }
        require(arb_overlaps(a.v,pold.v)&&b>0&&b<sold,"power or entropy");
        p=p+a;t=t+b;
      }else{
        p=p+pold;t=t+hull(0,upper(sold));
      }
    }
    int g=s==0?4:s==1?90:s==2?24:2;
    P=P+g*p;S=S+g*t;
    record("S2_spin"+std::to_string(s),t,36);
  }
  string extra;require(!(in>>extra),"extra");
  require(arb_overlaps(P.v,P1.v)&&S>0&&S<S1,"flux check");
  R k=S/(4*pi()*P1);
  R xcrit=2/sqrt(R(3)),c=16*xcrit/3-2,gain=k/k1;
  record("P",P,45);
  record("S2",S,41);
  record("k1",k1);record("k2",k,41);
  record("page1",page);record("page2_area",crossing(k,1),41);
  record("page2_over_B",gain,41);
  record("stable_x_min",xcrit);
  record("stable_cost_min",c);
  record("stability_gap_at_page",c-gain);
  record("earliest_stable_exchange",crossing(k,c),41);
  record("equal_mass_exchange",crossing(k,6),41);
  record("S1_over_B_at_equal_mass_exchange",6*k1/k,41);
  R x=3*(2+gain)/16;
  record("formal_x_at_page",x);
  record("formal_a1_at_page",3*x*x/4-1);
  record("formal_a2_at_page",3*x*x-1);
  record("formal_a3_at_page",27*x*x/4-1);
  R robust=16*sqrt(frac(2,3))/3-4;
  record("robust_gap",robust);
  require(robust>frac(1,3)&&x>frac(2,5)&&x<frac(1,2),"robust margin");
  // Same-state trace checks on transparent oscillators with mean 1/4.
  R occ=frac(1,4);
  R sb=log(1+2*occ),sf=-log(1-2*occ+2*occ*occ);
  require((exp(-sb)-frac(2,3)).contains_zero()&&(exp(-sf)-frac(5,8)).contains_zero(),"purities");
  record("Bose_S2_quarter",sb);
  record("Fermi_S2_quarter",sf);
  require(x<frac(9,16)&&x>frac(1,3)&&c-gain>3&&crossing(k,c)>page,"Page exclusion");
  for(int m=1;m<=4;++m){
    R a=3*m*m*x*x/4-1;
    require(m<=2 ? a<0 : a>0,"index at forced equality");
  }
  // Schwarzschild action, GS flux, radial index margin. G=b=r_s=1 in unit controls.
  R B=pi(),beta=4*pi(),M=frac(1,2);
  R I=beta*M/2;
  require((I-beta*beta/(16*pi())).contains_zero()&&(I-4*pi()*M*M).contains_zero(),"cigar");
  record("I_Schwarzschild",I);
  R h=sqrt(R(6)),F=2*sq(pi())*h/sqrt(8*pi());
  R GS=2*sq(pi())*(2*sq(h))/(16*pi())*(pi()/2);
  require((GS-sqrt(frac(3,2))*pi()*F/sqrt(8*pi())).contains_zero(),"GS canonical");
  record("I_GS_full",GS);record("GS_over_three_pi_quarters",GS/(3*pi()/4));
  record("GS_unit_canonical_flux_over_Mbar",sqrt(frac(3,2))*pi());
  record("I_thermal_flux",beta*pi());
  record("mean_curvature_AE_unit",3);
  record("mean_curvature_thermal_unit",2);
  record("GS_radial_Ricci",-sq(h));
  record("thermal_radial_Ricci",-2);
  R q=frac(1,2),b=1,m=(b+2*q*q/b)/3,z=sqrt(1-2*m/b+sq(q/b)),d=b*b*z;
  R A=beta*(b+sq(q)/b+sq(d)/power(b,3));
  require((1-sq(q/b)-3*sq(d)/power(b,4)).contains_zero()&&
          (A-2*beta*(m+b*z*z)).contains_zero(),"stationarity");
  record("charged_I2",A);record("charged_D",d);record("charged_b_hessian",beta*(4-2*sq(q/b))/b);
  // Three equal boundaries, dimensionless core-circle lapse 1/100.
  R v=frac(1,100),curv=3*v/2,offset=log((1+curv)/(1-curv))/2;
  R L=beta*v*sqrt(1-sq(curv));
  require(sinh(L/2)*sinh(offset)<1&&2*pi()>3*beta*v*curv,"pants collars");
  record("pants_seam_length",L);record("pants_inset",offset);
  record("pants_area",2*pi()-3*beta*v*curv);
  record("I_three",3*beta*(1+sq(v)/2)+pi());
  record("a1_equal_mass",frac(3,4)*sq(frac(3,2))-1);
  record("double_minus_cigars",4*beta*frac(3,2)/3-2*B);
  record("Delta_Euler",-128*sq(pi()));
  record("Delta_Weyl_equal_mass",128*pi()*beta/(9*frac(3,2))-128*sq(pi()));
  record("GPY_flip_c_G_over_R2",1/(32*pi()*K));
  // Flat blackbody heat at infinity for 30 bosons and 90 fermions.
  record("bath_rho_beta4",sq(pi())/30*(30+frac(7,8)*90));
  require(c>4&&gain<1&&crossing(k,6)>crossing(k,c),"order");
}
int main(int argc,char **argv){
  require(argc==2,"bits");
  precision=std::stoi(argv[1]);require(precision==256||precision==512,"precision");
  flint_set_num_threads(1);
  try{numeric();}
  catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
  flint_cleanup();
}
