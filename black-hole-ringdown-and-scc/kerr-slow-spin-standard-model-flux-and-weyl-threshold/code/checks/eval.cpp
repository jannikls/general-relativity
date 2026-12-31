#include "base.hpp"
// floating exploration only: reads double triples (beta,t,p), writes D
static A dd(double x){A r;arb_set_d(r.a,x);return r;}
int main(int argc,char**argv){
 prec=atoi(argv[1]);nt=atoi(argv[2]);
 vector<array<double,3>> in;array<double,3> v3;
 while(fread(v3.data(),8,3,stdin)==3)in.push_back(v3);
 vector<double> out(in.size());atomic<int> bad{0};
 parallel(in.size(),[&](int i){
  double v=NAN;
  for(int R:{10,13,17,22,30}){
   const double M=R*R,p=in[i][2],b=fabs(in[i][0]);
   if(M-R*p*.7<20)continue;
   double G=(R*(b+JJ*p/2)+JJ*(4+fabs(in[i][1])))/(M-R*p*.7+1);
   if(!(G<.8*M))continue;
   A d=valueD(dd(in[i][0]),dd(in[i][1]),dd(p),R);
   if(arb_is_finite(d.a)&&mag_cmp_2exp_si(arb_radref(d.a),-40)<0){v=arf_get_d(arb_midref(d.a),ARF_RND_NEAR);break;}
  }
  if(std::isnan(v))bad++;
  out[i]=v;});
 fwrite(out.data(),8,out.size(),stdout);fprintf(stderr,"n %zu bad %d\n",out.size(),(int)bad);
}
