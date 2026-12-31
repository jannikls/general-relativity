// Dump point enclosures for a separate, uncompactified derivative calculation.
#define main forest_main
#include "cover.cpp"
#undef main
int main(){
  prec=256;half=rat(1,2);quarter=rat(1,4);sixteenth=rat(1,16);
  int chart,i,j,k;
  while(cin>>chart>>i>>j>>k){
    Cert c(chart,{T(rat(i,65536)),T(rat(j,65536)),T(rat(k,65536))});
    for(auto a:{c.g0,c.fac*c.Z*c.gz,sq(c.Z)*c.ma,c.mg,c.hx,c.g,c.dg,c.lagP,c.P,c.gl*c.f}){
      arb_printn(a.range().mid().t,55,ARB_STR_NO_RADIUS);printf(" ");
    }
    puts("");
  }
}
