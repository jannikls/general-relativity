#include "ball.hpp"
// Infinite spheroidal operator: LDL inertia of finite section and Schur lower bound.
R eigen(double h,double l,double m,const R&c){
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
 R lo=-20,hi=100;
 for(int j=0;j<175;j++){R mid=(lo+hi)/2;if(count(mid,false)>k)hi=mid;else lo=mid;}
 R r=pw(R(2),-160),z=(lo+hi)/2;
 check(count(z-r,true)==k&&count(z+r,false)==k+1,"infinite eigenvalue");
 return z.widen(r);
}
struct Mode {string spin,freq;double h,l,m;};
string point(Mode job){
 R a(job.spin),w(job.freq);double h=job.h,l=job.l,m=job.m;
 R p=1+root(1-a*a),d=2*w*(p-1),c=a*w,E=eigen(h,l,m,c),lambda=E+c*(c-2*m);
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
 check(39<U&&U<41&&w<1&&0<w,"radial matching range");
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
 // D >= .94 U^2 and Re P_z/D <= 9/U. Weighted norm with exponent n.
 R denom=R(94)/100*n*(n+1-9)-q;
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
 R aterm=ent(thermal)-ent(back),gterm=aterm+x*(back-thermal);
 check(0<gterm&&0<em&&gam<1,"mode positivity");
 ostringstream o;o<<job.spin<<" "<<h<<" "<<l<<" "<<m<<" "<<job.freq<<"\t"<<E.str(28)<<"\t"<<gam.str(25)<<"\t"<<aterm.str(18)<<"\t"<<gterm.str(18)<<"\t"<<err.str(6)<<"\t"<<arb_rel_accuracy_bits(gam.z)<<"\n";
 return o.str();
}
int main(int argc,char**argv){
 prec=atoi(argv[1]);vector<Mode> jobs;Mode m;
 while(cin>>m.spin>>m.h>>m.l>>m.m>>m.freq)jobs.push_back(m);
 atomic<size_t> next{0};vector<thread> pool;vector<string> results(jobs.size());
 for(int j=0;j<atoi(argv[2]);j++)pool.emplace_back([&]{
  for(size_t p;(p=next++)<jobs.size();)results[p]=point(jobs[p]);
  flint_cleanup();
 });
 for(auto &t:pool)t.join();
 for(auto &s:results)cout<<s;
}
