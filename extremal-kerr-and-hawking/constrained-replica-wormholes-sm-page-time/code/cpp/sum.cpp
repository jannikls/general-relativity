#include "common.hpp"
#include <string>
struct Rates {
  R p,s;
  Rates operator+(const Rates &b)const {return {p+b.p,s+b.s};}
  Rates operator*(int n)const {return {p*n,s*n};}
};
R page(R beta){
  auto f=[](R x){return 1-sqrt(power(x/(1+x),3));};
  return hull(f(lower(beta)),f(upper(beta)));
}
void report(std::string name,Rates a,Rates b){
  auto emit=[&](std::string key,R x){record(name+"_"+key,x,37);};
  R beta=a.s/(4*pi()*a.p),blo=b.s/(4*pi()*b.p);
  emit("P",a.p);emit("S",a.s);
  emit("mu",a.p/4);emit("nu",a.s/2);
  emit("beta",beta);emit("page",page(beta));emit("peak",beta/(1+beta));
  emit("lifetime",4/(3*a.p));emit("crossing",4*page(beta)/(3*a.p));
  emit("P0",b.p);emit("S0",b.s);emit("beta0",blo);emit("page0",page(blo));
  emit("lost_P",1-b.p/a.p);emit("lost_S",1-b.s/a.s);
  record(name+"_shift",page(beta)-page(blo),29);
}
R read(std::string key,bool bound){
  std::string name,a,b;
  require(bool(std::cin>>name>>a>>b)&&key==name,"coverage");
  R l(a+"e-72"),h(b+"e-72");
  require(l.finite() && h.finite() && h>0 && !(l>h),"invalid record");
  return hull(bound?R(0):l,h);
}
void calculation(){
  std::map<int,Rates> full,low;
  for(int s:{0,1,2,4}){
    for(int j=s/2;j<=10;++j){
      std::string prefix=std::to_string(s)+"_"+std::to_string(j)+"_";
      auto rates=[&](std::string id){
        return Rates{read(prefix+"P_"+id,id!="band"),read(prefix+"S_"+id,id!="band")};
      };
      Rates v;
      if(j==10){
        v=rates("infinite");
        for(int i=10;i<44;++i)v=v+rates("barrier"+std::to_string(i));
      }else{
        v=rates("band");
        v=v+rates("IR");
        v=v+rates("UV");
      }
      record("mode_"+prefix+"P",v.p);record("mode_"+prefix+"S",v.s);
      full[s]=full[s]+v;
      if(j==s/2)low[s]=v;
    }
  }
  std::string extra;
  require(!(std::cin>>extra),"extra input");
  auto mix=[&](std::string name,int r,int f,int v,int g){
    auto q=[&](auto &m){return m[0]*r+m[1]*f+m[2]*v+m[4]*g;};
    report(name,q(full),q(low));
  };
  mix("scalar",1,0,0,0);mix("helicity",0,1,0,0);mix("weyl",0,2,0,0);
  mix("dirac",0,4,0,0);mix("photon",0,0,2,0);mix("graviton",0,0,0,2);
  mix("pg",0,0,2,2);mix("pg3w",0,6,2,2);mix("pg3d",0,12,2,2);
  mix("sm",4,90,24,0);mix("smg",4,90,24,2);mix("smg3d",4,96,24,2);
  R z2,z4;
  arb_zeta_ui(z2.v,2,precision);arb_zeta_ui(z4.v,4,precision);
  R pb=z2/(2*pi()*sq(4*pi())),pf=(z2-2*z2/4)/(2*pi()*sq(4*pi()));
  R sb=8*pi()*pb,sf=8*pi()*pf;
  record("B2_power",pb);record("B2_entropy",sb);
  record("F2_power",pf);record("F2_entropy",sf);
  record("thermal2",pf/pb);record("thermal4",(z4-2*z4/16)/z4);
  record("transparent_page",page(sb/(4*pi()*pb)));
}
int main(int argc,char **argv){
  require(argc==2,"bits");
  precision=std::stoi(argv[1]);require(precision==256||precision==512,"precision");
  flint_set_num_threads(1);
  try{calculation();}
  catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
  flint_cleanup();
}
