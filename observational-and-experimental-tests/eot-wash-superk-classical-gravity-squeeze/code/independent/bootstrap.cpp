// Independent normalized plug-in simulation. Data ordering follows the raw science table.
// Fisher scoring plus diagonal offset curvature, Armijo backtracking, Cholesky solve.
#include <array>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <thread>
#include <random>
#include <cmath>
#include <vector>
#include <cassert>
using namespace std;
using Parameter=array<double,7>;
using Signal=array<double,285>;
struct Response {
 double R,Q; Parameter theta; double coeff[285][7][3];
 Signal mu,sig;
} model[5];
struct Observations {Signal data;Parameter prior;};
struct Matrix {Parameter grad{},info[7]{};};
int epoch[285]; Signal separation,spread,error;
double sq(double x){return x*x;}
double deviance(Response& m, const Observations& obs, Parameter x, Matrix* deriv=nullptr, bool store=false) {
 double ans=0;
 for(int l=0;l<7;++l) {
  ans+=sq(x[l]-obs.prior[l]);
  if(deriv){deriv->grad[l]=x[l]-obs.prior[l];deriv->info[l][l]=1;}
 }
 const double z=x[0], e=x[1],g=1+.005*x[2];
 double power[7]={1},dz[7]={},ddz[7]={};
 for(int l=1;l<7;++l){power[l]=power[l-1]*z;dz[l]=l*power[l-1];ddz[l]=l*dz[l-1];}
 double curvature[7]={};
 for(int i=0;i<285;++i){
  const int j=epoch[i],h=i/95;
  constexpr double a[]={.376,.961,.722},b[]={5.046,3.579,2.717},c[]={.824,.979,.324},d[]={-1.216,-4.715,-2.862};
  double f=0,fz=0,fzz=0,fe=0,fze=0;
  for(int l=0;l<7;++l){
   auto v=m.coeff[i][l]; double val=v[0]+v[1]*e+v[2]*e*e, slope=v[1]+2*e*v[2];
   f+=val*power[l];fz+=val*dz[l];fzz+=val*ddz[l];fe+=slope*power[l];fze+=slope*dz[l];
  }
  const double dec=c[h]*exp(d[h]*(separation[i]+1.4*z)/1000);
  const double freq=(b[h]+dec)*.035,phase=freq*x[j],co=cos(phase);
  const double scale=a[h]+(1-a[h])*co,mult=g*scale,raw=mult*f;
  const double u=spread[i]*mult*fz,var=sq(error[i])+sq(u),res=raw-obs.data[i],w=1/var;
  ans+=res*res*w+log(var/sq(error[i]));
  if(store){m.mu[i]=raw;m.sig[i]=sqrt(var);}
  if(!deriv)continue;
  const double sine=-g*(1-a[h])*sin(phase);
  const double dg[]={sine*x[j]*.035*dec*d[h]*.0014,0,.005*scale,sine*freq};
  const double df[]={fz,fe,0,0},du[]={fzz,fze,0,0};
  const int indices[]={0,1,2,j};
  double M[4],L[4];
  for(int l=0;l<4;++l){
   M[l]=df[l]*mult+f*dg[l];
   L[l]=u*w*spread[i]*(mult*du[l]+fz*dg[l]);
   deriv->grad[indices[l]]+=res*w*M[l]+(1-res*res*w)*L[l];
   for(int k=0;k<=l;++k)deriv->info[indices[l]][indices[k]]+=M[l]*M[k]*w+2*L[l]*L[k];
  }
  curvature[j]-=res*w*f*g*(1-a[h])*co*freq*freq;
 }
 if(deriv)for(int j=3;j<7;++j)
  deriv->info[j][j]+=max(0.,curvature[j]);
 return ans;
}
Parameter solve(Matrix system) {
 Parameter v=system.grad;
 auto& a=system.info;
 for(int i=0;i<7;++i) {
  for(int j=0;j<=i;++j){
   for(int k=0;k<j;k++)a[i][j]-=a[i][k]*a[j][k];
   if(i==j){a[i][j]=sqrt(a[i][j]);v[i]/=a[i][j];}
   else {a[i][j]/=a[j][j];v[i]-=a[i][j]*v[j];}
  }
 }
 for(int i=6;i>=0;--i){
  for(int j=i+1;j<7;++j)v[i]-=a[j][i]*v[j];
  v[i]/=a[i][i];
 }
 return v;
}
double profile(Response& m,const Observations& obs,int& stalled){
 Parameter x=m.theta;
 Matrix H;
 double cost=deviance(m,obs,x,&H);
 for(int it=0;it<160;++it){
  auto direction=solve(H);
  double improvement=0;
  for(int k=0;k<7;++k)improvement+=H.grad[k]*direction[k];
  assert(isfinite(improvement));if(improvement<1e-10)return cost;
  double step=1;
  for(;;){
   Parameter next;
   for(int k=0;k<7;++k){next[k]=x[k]-step*direction[k];if(k>=3)next[k]=abs(next[k]);}
   Matrix J;double test=deviance(m,obs,next,&J);
   if(test<=cost-1e-4*step*improvement){H=J;cost=test;x=next;break;}
   step*=.5;
   if(step<1e-9){++stalled;return cost;}
  }
 }
 ++stalled;return cost;
}
int main(int argc,char** argv){
 int n=stoi(argv[1]),threads=stoi(argv[2]);
 ifstream tab(".work/torques"),resp(argc>3?".work/fine.in":".work/bootstrap.in");
 Observations obs{};
 for(int i=0;i<95;++i){
  int id;double s,ds;tab>>id>>s>>ds;
  for(int j=i;j<285;j+=95){
   tab>>obs.data[j]>>error[j];
   epoch[j]=id<6400?3:id<6800?4:id<6900?5:6;
   separation[j]=s+3.9;spread[j]=ds/1.4;
  }
 }
 cout<<setprecision(11);
 for(auto& m:model){
  resp>>m.R>>m.Q;for(auto& x:m.theta)resp>>x;
  for(auto& table:m.coeff)for(auto& poly:table)for(auto& v:poly)resp>>v;
  assert(resp&&tab);
  int flags=0;double v=deviance(m,obs,m.theta,nullptr,true);
  double q=profile(m,obs,flags);
  cout<<"data "<<m.R<<" predicted vs refitted "<<v<<" "<<q<<" shift from high order "<<q-m.Q<<endl;
  assert(abs(q-m.Q)<.0001 && flags==0); m.Q=q;
 }
 for(int r=1;r<5;++r){
  int hits[2]{},flags=0;
  for(int h=0;h<2;++h){
   vector<thread> workers;
   vector<int> pass(threads),stall(threads);
   for(int ti=0;ti<threads;++ti)workers.emplace_back([&,ti]{
    auto& truth=model[h?r:0];
    seed_seq seq{argc>3?572891:197709,ti,h,r};
    mt19937 gen(seq);normal_distribution<double> noise;
    Observations draw{};
    for(int k=ti;k<n;k+=threads){
     for(int l=0;l<7;l++){draw.prior[l]=truth.theta[l]+noise(gen);if(l>=3)draw.prior[l]=abs(draw.prior[l]);}
     for(int i=0;i<285;i++)draw.data[i]=truth.mu[i]+noise(gen)*truth.sig[i];
     double q0=profile(model[0],draw,stall[ti]),qr=profile(model[r],draw,stall[ti]);
     assert(isfinite(qr+q0));
     pass[ti]+=(qr-q0>=model[r].Q-model[0].Q);
    }
   });
   for(auto& job:workers)job.join();
   for(auto v:pass)hits[h]+=v;
   for(auto v:stall)flags+=v;
  }
  cout<<"test "<<model[r].R<<" n "<<n<<" k0 "<<hits[0]<<" kR "<<hits[1]<<" CLs "<<double(hits[1])/hits[0]<<" flags "<<flags<<endl;
 }
}
