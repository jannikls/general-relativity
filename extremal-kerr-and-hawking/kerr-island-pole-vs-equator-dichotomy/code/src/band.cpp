#include "ball.hpp"
// Infinite spheroidal operator: LDL inertia of finite section and Schur lower bound.
R eigen(double h,double l,double m,const R&c, array<R,17>& moments, R& densityError){
 const int N=28;
 R a[N+2],b[N+2],d[N+2],e[N+2],f[N+2];
 double base=max(h,abs(m));int k=l-base;
 for(int i=0;i<N+2;i++){
  double j=base+i,r=j+1;
  a[i]=j?R(-m*h)/(j*(j+1)):R(0);
  b[i]=root(R((r*r-m*m)*(r*r-h*h))/(4*r*r-1))/r;
 }
 for(int i=0;i<N;i++){
  double j=base+i;
  d[i]=R(j*(j+1)-h*(h+1))+2*h*c*a[i]-c*c*(a[i]*a[i]+b[i]*b[i]+(i?b[i-1]*b[i-1]:R(0)));
  e[i]=b[i]*c*(2*h-c*(a[i]+a[i+1])); f[i]=-c*c*b[i]*b[i+1];
 }
 R V=2*h*c+c*c;
 auto count=[&](const R&t,bool lower){
  R gap=(base+N)*(base+N+1)-h*(h+1)-V-t;check(0<gap,"tail block");
  R penalty=lower?V*V/gap:R(0),D[N+2],B[N+2];
  for(int i=0;i<N;i++){D[i]=d[i]-t-(i>=N-2?penalty:R(0));B[i]=e[i];}
  int n=0;
  for(int i=0;i<N;i++){
   check(0<D[i]||D[i]<0,"ambiguous inertia");n+=D[i]<0;
   D[i+1]=D[i+1]-B[i]*B[i]/D[i];
   D[i+2]=D[i+2]-f[i]*f[i]/D[i];
   B[i+1]=B[i+1]-B[i]*f[i]/D[i];
  }return n;
 };
 R lo=-40,hi=100;
 for(int j=0;j<124;j++){R mid=(lo+hi)/2;if(count(mid,false)>k)hi=mid;else lo=mid;}
 R r=pw(R(2),-102),z=(lo+hi)/2;
 check(count(z-r,true)==k&&count(z+r,false)==k+1,"infinite eigenvalue");
 
 // A finite normalized witness in j <= 16. Verify by the residual in the full operator.
 R gap=R(1)/2;
 check(count(z-gap,true)==k&&count(z+gap,false)==k+1,"spectral isolation");
 int M=1+int(16-base);
 R vec[64],D[64],B[64];
 R shift=z+pw(R(2),-25);
 for(int j=0;j<M;j++){D[j]=d[j]-shift;B[j]=e[j];}
 vec[k]=1;
 for(int j=0;j<M;j++){
  D[j+1]=D[j+1]-B[j]*B[j]/D[j];D[j+2]=D[j+2]-f[j]*f[j]/D[j];
  B[j+1]=B[j+1]-B[j]*f[j]/D[j];
 }
 for(int it=0;it<4;it++){
  for(int j=0;j<M;j++){
   if(j+1<M)vec[j+1]=vec[j+1]-B[j]*vec[j]/D[j];
   if(j+2<M)vec[j+2]=vec[j+2]-f[j]*vec[j]/D[j];
  }
  R norm;
  for(int j=M-1;j>=0;j--){
   vec[j]=((vec[j]-B[j]*vec[j+1]-f[j]*vec[j+2])/D[j]).mid();
   norm=norm+vec[j]*vec[j];
  }
  norm=root(norm);check(0<norm,"witness norm");
  for(int j=0;j<M;j++)vec[j]=vec[j]/norm;
 }
 R res=r;
 for(int j=0;j<M+2;j++){
  R y=(d[j]-z)*vec[j]+e[j]*vec[j+1]+f[j]*vec[j+2];
  if(j)y=y+e[j-1]*vec[j-1];
  if(j>1)y=y+f[j-2]*vec[j-2];
  res=res+magR(y);
 }
 // distance between unit vectors <= 2 * residual / gap.
 R delta=4*res;
 R err=3*(res+(1+h*(h+1)+magR(z)+r+V)*delta);
 R sup=0;
 for(int j=0;j<M;j++)sup=sup+root(base+j+.5)*magR(vec[j]);
 densityError=err*(2*sup+err);
 check(densityError<1,"angular residual");
 // For products <v,P_n(X)v>, paths of length <=32 returning to support need at most 16 extra sites.
 R u[64],v[64],aa[64],bb[64];
 for(int j=0;j<M+17;j++){
  double l0=base+j,jp=l0+1;
  aa[j]=l0?R(-m*h)/(l0*(l0+1)):R(0);
  bb[j]=root(R((jp*jp-m*m)*(jp*jp-h*h))/(4*jp*jp-1))/jp;u[j]=vec[j];
 }
 moments[0]=1;
 for(int n=1;n<=32;n++){
  R val;
  for(int j=0;j<M+16;j++){
   R xu=aa[j]*u[j]+bb[j]*u[j+1]+(j?bb[j-1]*u[j-1]:R(0));
   v[j]=((2*n-1)*xu-(n-1)*v[j])/n;
   if(j<M)val=val+v[j]*vec[j];
  }
  swap(u,v);if(n%2==0)moments[n/2]=val;
 }
 return z.widen(r);
}
struct Mode {string spin,freq;double h,l,m;};
R point(Mode job,R a,R w,array<R,17>& mu,R& denErr){
 double h=job.h,l=job.l,m=job.m;
 R p=1+root(1-a*a),d=2*w*(p-1),c=a*w,E=eigen(h,l,m,c,mu,denErr),lambda=E+c*(c-2*m);
 R k=2*p*w-a*m,t=w*p;
 Z i=imagZ(),y=1,dy=0;
 const int N=146;
 int steps=0;
 R u=0;
 // Transfer columns prevent wrapping of state uncertainty through individual recurrences.
 while(u.d()+t.d()<39.95){
  R U=t+u,D=u*(u+d),B=d+2*u,H=w*k+u*(2*t+u);
  Z P=Z((1+h)*B)-2*i*Z(H),Q=Z(-lambda)-(4*h+2)*i*Z(U),P1=2*(1+h)-4*i*Z(U),Q1=-(4*h+2)*i;
  bool first=!steps++;
  R z(first?.23*d.d():min({.22*u.d(),1.15,3*D.d()/magZ(P).d(),40-U.d()}));
  check(0<z&&steps<160,"step size");
  // For all n >= N-1 use upper bounds after dividing through by n^2.
  R L=N-1,A1,A2,A3;
  if(first){
   check(0<d-magZ(P)/L,"regular denominator");
   A1=z*(1+magZ(P1)/L+magZ(Q)/(L*L))/(d-magZ(P)/L);
   A2=z*z*(2/L+magZ(Q1)/(L*L))/(d-magZ(P)/L);
  }else{
   A1=z*(B+magZ(P)/L)/D;
   A2=z*z*(1+magZ(P1)/L+magZ(Q)/(L*L))/D;
   A3=z*z*z*(2/L+magZ(Q1)/(L*L))/D;
  }
  R rho=.875;
  check(A1/rho+A2/(rho*rho)+A3/pw(rho,3)<1,"Taylor majorant");
  auto step=[&](Z Y,Z Yp){
   Z prev=0,v=Y,g=Yp*Z(z),sum=Y,ds=0;
   for(int j=0;j<N;j++){
    Z r=Z(z)*(double(j*(j-1))+double(j)*P1+Q)*v+Z(z*z)*(Q1-2.*i*(j-1.))*prev;
    if(first)g=-r/((j+1.)*(P+Z(j*d)));
    sum=sum+g;ds=ds+(j+1.)*g;
    Z next=first?Z(0):-Z(z)*((j+1.)*(P+Z(j*B))*g+r)/Z(D*((j+1.)*(j+2.)));
    prev=v;v=g;g=next;
   }
   // sums through N. For ordinary steps g already encloses u_{N+1}.
   R M=magZ(prev)+magZ(v)+magZ(g);
   R err=M/(1-rho),der=err*(N+1+1/(1-rho));
   return make_pair(sum.widen(err),ds.widen(der)/Z(z));
  };
  auto col=step(1,0);
  if(first){y=col.first;dy=col.second;}
  else{auto b=step(0,1);Z yt=y*col.first+dy*b.first;dy=y*col.second+dy*b.second;y=yt;}
  u=u+z;
 }
 // Jost column as a Volterra fixed point on the *whole* exterior U >= U0.
 R U=t+u,D=u*(u+d),H=w*k+u*(2*t+u);
 check(39<U&&U<41&&w<3&&0<w,"radial matching range");
 double b=2*h-1;
 auto A=[&](int j){double r=b-j;return Z(r*(r+1-2*h)-2*h-lambda);};
 auto B=[&](int j){double r=b-j;return -2.*r*(Z(w*(r-h))+i*Z(c*(c-m)));};
 auto C=[&](int j){double r=b-j;return Z(c*c*r*(r-1));};
 const int n=38;
 Z coef[n+1],S=1,Sp=0;coef[0]=1;
 R res=0;
 for(int j=0;j<=n+2;j++){
  Z v=j<=n?A(j)*coef[j]:Z(0);
  if(j>0&&j<=n+1)v=v+B(j-1)*coef[j-1]/Z(U);
  if(j>1)v=v+C(j-2)*coef[j-2]/Z(U*U);
  if(j<n){coef[j+1]=i*v/Z(2*(j+1)*U); S=S+coef[j+1];Sp=Sp-(j+1.)*coef[j+1]/Z(U);}
  else res=res+magZ(v);
 }
 R q=magZ(A(0))+magZ(B(0))/U+magZ(C(0))/(U*U);
 // D >= .84 U^2 and Re P_z/D <= 9/U. Weighted norm with exponent n.
 R denom=R(84)/100*n*(n+1-9)-q;
 check(0<denom,"infinity contraction");
 R err=res/denom;
 S.widen(err);Sp.widen(n*err/U);
 Z inc=Z(pw(U/w,int(b)))*(y*(Z(D)*conjZ(Sp+Z(b/U)*S)+(2*i*Z(H)-Z(h*(2*u+d)))*conjZ(S))-dy*Z(D)*conjZ(S))/(2*i*Z(w*w));
 R z=k/w,bb=(p-1)/w;
 R F=h==0?z:h==.5?z*z+bb*bb/4:h==1?z*(z*z+bb*bb):z*(z*z+bb*bb)*(z*z+4*bb*bb);
 R gam=F/pw(magZ(inc),2);
 R x=4*piR()*p*magR(w-a*m/(2*p))/(p-1);
 bool f=h==.5,sr=k<0;
 R thermal=1/(expR(x)+(f?1:-1)),em=gam*(sr?(f?1-thermal:-1-thermal):thermal);
 R back=sr?thermal+em:thermal-em;
 auto ent=[&](R r){check(0<r&&(!f||r<1),"occupation");R h1=f?1-r:1+r;return (f?-1:1)*h1*ln(h1)-r*ln(r);};
 check(0<em,"transmission");
 return ent(thermal)-ent(back);
}
#include <flint/arb_hypgeom.h>
#define main response_program
#include "response.cpp"
#undef main
struct Node{Mode mode;R a,w,weight;};
struct Result{V v;R err;};
int main(int argc,char**argv){
 prec=atoi(argv[1]);string id,spin;int mask,L,g;
 while(cin>>id>>spin>>mask>>L>>g){
  R a(spin),s=root(1-a*a),om=a/(2*(1+s)),temp=s/(4*piR()*(1+s));
  vector<Node> nodes;
  for(int j=0;j<4;j++)if(mask&(1<<j)){
   double h=vector<double>{0,.5,1,2}[j];
   for(double l=h;l<=L+.5;l++)for(double m=-l;m<=l;m++){
    R sync=m*om;
    for(int dir:{-1,1}){
     if(dir<0&&m<=0)continue;
     R low=dir>0&&m<0?-sync/temp:R(0),upper=dir>0?R(34):sync/temp;
     for(int cut:{2,5,9,14,20,27,34,44,56,70,90,120,160,250}){
      if(!(low<upper))break;
      R hi=R(cut)<upper?R(cut):upper;
      if(!(low<hi))continue;
      for(int k=0;k<g;k++){
       R x,w;arb_hypgeom_legendre_p_ui_root(x.z,w.z,g,k,prec);
       R tau=(hi+low+x*(hi-low))/2;
       R weight=w*temp*(hi-low)*(h>0?2:1)/(4*piR());
       nodes.push_back({{spin,"",h,l,m},a,sync+dir*tau*temp,weight});
      }
      low=hi;
     }
     check(!(low<upper),"panels");
    }
   }
  }
  atomic<size_t> next{0};vector<thread> pool;vector<Result> results(nodes.size());
  for(int j=0;j<atoi(argv[2]);j++)pool.emplace_back([&]{
   for(size_t p;(p=next++)<nodes.size();){
    auto node=nodes[p];auto &r=results[p];
    R f=point(node.mode,node.a,node.w,r.v,r.err)*node.weight;
    for(auto &x:r.v)x=f*x;
    r.err=r.err*magR(f);
   }
   flint_cleanup();
  });
  for(auto &t:pool)t.join();
  map<double,Result> sum;
  for(size_t j=0;j<nodes.size();j++){
   Result &r=sum[nodes[j].mode.h];
   for(int i=0;i<K;i++)r.v[i]=r.v[i]+results[j].v[i];
   r.err=r.err+results[j].err;
  }
  auto print=[&](string who,array<int,4> count){
   V v;R err;
   for(int k=0;k<4;k++){
    if(!count[k])continue;
    auto &r=sum.at(vector<double>{0,.5,1,2}[k]);
    err=err+count[k]*r.err;
    for(int i=0;i<K;i++)v[i]=v[i]+count[k]*r.v[i];
   }
   Sol y(a,v);
   R q=s-s*s*(1-s)/(4*(1+s)),dy=2*err/(piR()*q);
   y.po.widen(dy);y.eq.widen(dy);y.hi.widen(dy);
   cout<<id<<" "<<spin<<" "<<who<<" "<<L<<" "<<g<<" "<<nodes.size()<<"\t"<<v[0].str(15)<<"\t"<<y.po.str(14)<<"\t"<<y.eq.str(14)<<"\t"<<bounds(y.hi)<<"\t"<<dy.str(5)<<endl;
  };
  if(mask&1)print("scalar",{1,0,0,0});
  if(mask&2)print("weyl",{0,1,0,0});
  if(mask&4)print("photon",{0,0,1,0});
  if(mask&8)print("grav",{0,0,0,1});
  if((mask&12)==12)print("pg",{0,0,1,1});
  if((mask&14)==14)print("light",{0,3,1,1});
  if(mask==15)print("full",{4,45,12,1});
 }
 return 0;
}
