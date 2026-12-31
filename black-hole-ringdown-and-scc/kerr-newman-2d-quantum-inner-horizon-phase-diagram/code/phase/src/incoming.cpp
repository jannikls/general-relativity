// Second flux implementation at finite a, incoming spherical channels.
// Share ONLY the radial solver, angular discretization, linear solve and Gauss nodes.
#define main archived_main
#include "coupr.cpp"
#undef main
#include <iomanip>
#include <iostream>
using std::cout;
R power(R Q,R a,int l,int m,R w,bool all=false,int cut=0){
  int pad=a==0?0:1;
  Sys<C> s(a,Q,m,w,all?1:l-pad,all?cut:l+pad);
  Mat<C> D,J;
  s.maps(D,J);
  int n=s.n1+s.n2;
  Mat<C> T(n,n);
  for(int j=0;j<n;j++)
    for(int k=0;k<n;k++)
      if(k<s.n2 && j<s.n2) T(k,j)=s.U2[j*s.n2+k]*2;
      else if(k>=s.n2 && j>=s.n2) T(k,j)=s.U1[(j-s.n2)*s.n1+k-s.n2]/Q;
  auto Y=s.solve(J,T);
  R d=s.d.real(),A=s.Ap.real(),H=s.Am.real(),p=w-m*a/H,q=w-m*a/A;
  R plus=0,minus=0;
  for(int j=0;j<n;j++){
    int ell=j<s.n2?s.L2[j]:s.L1[j-s.n2];
    if(all?ell>l:ell!=l)continue;
    for(int i=0;i<n;i++){
      C z=0;
      for(int k=0;k<n;k++)z+=D(i,k)*Y(k,j);
      R weight=i<s.n2?R(.25):Q*Q;
      minus+=weight*std::norm(z);
      plus+=weight*std::norm(Y(i,j));
    }
  }
  R thermal=-1/std::expm1(-2*PI*p*H/d);
  return w*w*w*(minus/(H*(d*d+H*H*p*p))-p/q*thermal*plus/(A*(d*d+A*A*q*q)))*H/(4*PI*PI*d*d);
}
int main(int argc,char**argv){
  if(argc<6||argc==7)return 2;
  R Q=strtold(argv[1],nullptr),da=strtold(argv[2],nullptr),dq=strtold(argv[3],nullptr);
  int L=atoi(argv[4]),N=atoi(argv[5]);RM x,wt;gl(N,x,wt);
  R d=std::sqrt(1-Q*Q),km=d/((1-d)*(1-d));
  RM cuts={0};
  for(R t:{.085,.17,.255,.34,.425,.51,.595,.68,.77,.88,1.,1.16,1.35,1.6,1.93,2.4,3.,3.8,5.,6.6,9.,12.,16.,22.,30.,41.,56.,76.,105.,145.})if(t<km*5)cuts.push_back(t);
  cuts.push_back(5*km);
  int np=cuts.size()-1;
  auto node=[&](int i,int j){return (cuts[i]+cuts[i+1]+(cuts[i+1]-cuts[i])*x[j])/2;};
  cout<<std::setprecision(13);
  if(argc>6){
    int mm=atoi(argv[6]),pad=atoi(argv[7]);R sum=0;
    for(int m=-mm;m<=mm;m++){
      R val=0;
      for(int k=0;k<N*np;k++){
        int i=k/N,j=k%N;
        R w=node(i,j);
        val+=power(Q,da,L,m,w,true,L+pad)*wt[j]*(cuts[i+1]-cuts[i])/2;
      }
      cout<<"m "<<m<<" val "<<val<<std::endl;sum+=val;
    }
    cout<<"full Q "<<Q<<" a "<<da<<" L "<<L<<" N "<<N<<" mm "<<mm<<" extra "<<pad<<" C "<<sum<<std::endl;
    return 0;
  }
  R slope=0,base=0,c2=0,c2h=0;
  for(int l=1;l<=L;l++){
    R qprime=0,zer=0,a2=0,half=0;
    for(int k=0;k<N*np;k++){
      int i=k/N,j=k%N;
      R w=node(i,j),scale=(2*l+1)*wt[j]*(cuts[i+1]-cuts[i])/2;
      R orig=power(Q,0,l,0,w);
      zer+=scale*orig;
      qprime+=scale*(power(Q+dq,0,l,0,w)-power(Q-dq,0,l,0,w))/(2*dq);
      auto second=[&](R a){
        R z=power(Q,a,l,0,w);
        // Trace of magnetic dependence u+v*m^2 at second order
        R av=(power(Q,a,l,1,w)+power(Q,-a,l,1,w))/2;
        return scale*((z-orig)+(av-z)*l*(l+1)/3)/(a*a);
      };
      if(da>0){a2+=second(da);half+=second(da/2);}
    }
    cout<<"l "<<l<<" base "<<zer<<" slope "<<qprime<<" c2 "<<a2<<" half "<<half<<std::endl;
    slope+=qprime;base+=zer;c2+=a2;c2h+=half;
  }
  R est=(4*c2h-c2)/3;
  cout<<"Q "<<Q<<" da "<<da<<" dq "<<dq<<" L "<<L<<" N "<<N<<" C0 "<<base<<" slope "<<slope<<" C2 "<<c2<<" half "<<c2h<<" ext "<<est<<" Newton "<<Q-base/slope<<" motion "<<-est/slope<<std::endl;
}
