#include "ball.hpp"
#include <fstream>
#include <map>
int main(int argc,char**argv){
 CHECK(argc==2);prec=atoi(argv[1]);cout<<"FLINT "<<FLINT_VERSION<<" precision "<<prec<<endl;
 ifstream f("data/samples.txt");CHECK(f.good());
 map<string,int> counts;string kind,a,b,s,t;R worst;
 auto get=[&](){CHECK(f>>s>>t);return err(dec(s.c_str()),dec(t.c_str()));};
 while(f>>kind>>a>>b){
  counts[kind]++;
  if(kind=="cut"||kind=="photon"||kind=="weyl"){
   CHECK(f>>s);R u=dec(s.c_str());
   if(kind=="cut"){if(b=="8")CHECK(u<rat(1,100));else CHECK(u>rat(36,1000));}
   else if(kind=="photon"){if(a=="0.8903267")CHECK(u<0);else CHECK(u>0);}
   else if(stoi(b)>=40){if(a=="0.86650")CHECK(u>0);else CHECK(u<0);}
   continue;
  }
  R c=get(),v=get(),p=get(),g=get(),h=g+p,m=4*c+45*v+12*p;
  CHECK(g>0&&h>0&&m+g>0);
  if(kind=="appendix"){
   R x=get(),y=get();
   CHECK(arb_overlaps(h.v,x.v)&&arb_overlaps((m+g).v,y.v));
   CHECK(x>0&&y>0);
  }
  if(m<0&&kind=="spectra")worst=mx(worst,-m/g);
 }
 CHECK(f.eof()&&counts["spectra"]==570&&counts["appendix"]==171&&counts["fresh"]==1184);
 CHECK(counts["photon"]==9&&counts["weyl"]==12&&counts["cut"]==2);
 for(auto&i:counts)cout<<"rows "<<i.first<<" "<<i.second<<endl;
 record("worst",worst);CHECK(worst>rat(13,100)&&worst<rat(131,1000));
}
