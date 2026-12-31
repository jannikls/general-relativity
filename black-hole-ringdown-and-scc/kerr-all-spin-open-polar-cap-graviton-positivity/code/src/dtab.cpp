// certified lower bounds of D on boxes. stdin: e0 e1 p0 p1 t0 t1 b0 b1 (1e-4 units); argv prec P0 PN target maxdepth step
#include "tm.hpp"
static double lo_(const A&x){return arf_get_d(arb_midref(low(x).a),ARF_RND_DOWN);}
double stp=.025;static double PH[6]={.4,.8,1.0472,.6,.25,1.2};static int last=0;long cnt=0;
DO run(const double*L,const double*H,double tg){DO b;b.ok=false;b.why="";b.Dc=0;b.low=A(-9);double e0=(L[0]+H[0])/4;for(int j=0;j<4;j++){int jj=(last+j)%6;DO x;x.ok=false;x.why="thr";cnt++;try{x=getenv("CF")?dtm(L,H,atoi(getenv("CF")),atof(getenv("CW")),atof(getenv("CP")),PH[jj],stp,.0004*std::min(1.,2.5/std::max(H[3],.1))):dtm(L,H,H[3]>15?22:e0<.06?16:14,H[3]>15?.085:e0<.06?.12:.1,e0<.06?45:60,PH[jj],stp,.0004*std::min(1.,2.5/std::max(H[3],.1)));}catch(TMerr&){}
  if(x.ok&&(!b.ok||b.low<x.low)){b=x;}if(!x.ok&&!b.ok)b.why=x.why;if(b.ok&&(lo_(b.low)>-tg||b.sumc<.003)){last=jj;return b;}}return b;}
double rec(double*L,double*H,double tg,int dep){DO o=run(L,H,tg);double v=o.ok?lo_(o.low):-9;if(v>-tg||dep<=0)return v;double wt[4]={1.5,1,1.6,1};int m=0;double mx=-1;for(int k=0;k<4;k++){double q=(H[k]-L[k])*wt[k];if(q>mx)mx=q,m=k;}double c=(L[m]+H[m])/2,s=H[m];H[m]=c;double r=rec(L,H,tg,dep-1);H[m]=s;s=L[m];L[m]=c;r=std::min(r,rec(L,H,tg,dep-1));L[m]=s;return std::max(r,v);}
int main(int argc,char**argv){check(argc>=6,"arguments");prec=atoi(argv[1]);check(prec==256||prec==512,"precision");int P0=atoi(argv[2]),PN=atoi(argv[3]);check(0<=P0 && P0<PN,"partition");double tg=atof(argv[4]);int md_=atoi(argv[5]);if(argc>6)stp=atof(argv[6]);double v[8];long id=0;
 while(scanf("%lf %lf %lf %lf %lf %lf %lf %lf",v,v+1,v+2,v+3,v+4,v+5,v+6,v+7)==8){long me=id++;if(me%PN!=P0)continue;double L[4],H[4];for(int k=0;k<4;k++)L[k]=std::nextafter(v[2*k]/1e4,-INFINITY),H[k]=std::nextafter(v[2*k+1]/1e4,INFINITY);cnt=0;
  if(md_<0){DO o=run(L,H,tg);printf("%ld %d low %.6f Dc %.6f rem %.3g rad %.3g %s\n",me,o.ok,o.ok?lo_(o.low):-9.,o.Dc,o.sumc,o.rad,o.why);}
  else {const double result=rec(L,H,tg,md_);printf("%ld %.12f %ld\n",me,result-1e-8,cnt);}fflush(stdout);}}
