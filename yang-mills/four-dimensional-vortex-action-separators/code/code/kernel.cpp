// Independent full-action tests of the periodic lattice routines.
#define main ladder_main
#include "ladder.cpp"
#undef main
#include <cassert>
double score(const Box &B,const Field &f,double t){
 double tot=0;
 for(int x=0;x<B.V;x++)for(int a=0;a<4;a++){
  for(int b=a+1;b<4;b++){
   Q p=f[x][a]*f[B.up[x][a]][b]*(~f[B.up[x][b]][a])*(~f[x][b]);
   tot+=p.a*B.sign(x,a,b,t);
  }
  tot-=kap*f[x][a].higgs();
 }
 return tot;
}
int main(){
 RNG r{mt19937_64(478912),{}};
 for(int n:{2,4,6,8}){
  Box B(n);
  Replica rep(B,0);
  for(auto &site:rep.f)for(auto &q:site)q=r.hb({0,0,0,0},1);
  double delta=0,shift=0;
  for(int i=0;i<60;i++){
   double t=2*r.u()-1;
   int x=r.gen()%B.V,a=i%4,z=B.up[x][a]; Q st{0,0,0,0}; auto &f=rep.f;
   for(int b=0;b<4;b++)if(a!=b){
    int y=B.dn[x][b];
    st=st+(f[z][b]*(~f[B.up[x][b]][a])*(~f[x][b]))*B.sign(x,a,b,t)
       +((~f[B.up[y][a]][b])*(~f[y][a])*f[y][b])*B.sign(y,a,b,t);
   }
   Q old=f[x][a],q=r.hb({0,0,0,0},1);
   double g=score(B,f,t); f[x][a]=q;
   delta=max(delta,abs((score(B,f,t)-g)-((q*st).a-(old*st).a-kap*(q.higgs()-old.higgs()))));
   rep.sums(B);
   double v=score(B,f,-1), logw=rep.logw(t);
   shift=max(shift,abs(score(B,f,t)-v-(1+t)*rep.stack[0]));
   rep.shift(B,-1,r);
   shift=max({shift,abs(score(B,f,-1)-v),abs(rep.logw(t)-logw)});
  }
  cout<<"N "<<n<<" staple "<<delta<<" shift "<<shift<<endl;
  assert(delta<1e-7&&shift<1e-7);
 }
 Q st{.2,-1,.4,.7}; double k=sqrt(st.sq())*beta;
 double mean=0,err=0;
 for(int j=0;j<200000;j++){
  Q q=r.hb(st,beta);mean+=(q*st).a/sqrt(st.sq());err=max(err,abs(q.sq()-1));
 }
 double a=0,b=0;
 for(int j=0;j<100000;j++){
  double x=M_PI*(j+.5)/100000, w=sin(x)*sin(x)*exp(k*cos(x));
  a+=cos(x)*w;b+=w;
 }
 cout<<"HB mean "<<mean/200000<<" quadrature "<<a/b<<" norm error "<<err<<endl;
 assert(abs(mean/200000-a/b)<.005&&err<1e-12);
 cout<<"PASS"<<endl;
}
