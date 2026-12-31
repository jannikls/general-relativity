// Massless neutral Weyl field on Kerr-Newman: inner-horizon flux. T=(1/(4 pi^2 (r_-^2+a^2))) sum_jm int E dw, E=-p[ |f(r-)|^2-(1-nF(p)) ]/|f(inf)|^2
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
#include <functional>
typedef long double R; typedef std::complex<R> C; const C I(0,1); const R PI=acosl(-1.0L);
R Q,a,d,rp,rm,cc;
R lam2(int tj,int tm,R w){ // Teukolsky s=-1/2 eigenvalue by matrix in l-basis; lambda^2=A+a^2w^2-2amw
  R c=a*w,s=-0.5L,m=tm/2.0L; int N=8; int t0=std::abs(tm); std::vector<R>l(N);for(int i=0;i<N;i++)l[i]=t0/2.0L+i;
  std::vector<R>X(N*N,0),M(N*N,0);for(int i=0;i<N;i++){X[i*N+i]=-m*s/(l[i]*(l[i]+1));if(i+1<N){R k=l[i+1];X[i*N+i+1]=X[(i+1)*N+i]=sqrtl((k*k-m*m)*(k*k-s*s)/(4*k*k-1))/k;}}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){R x2=0;for(int k=0;k<N;k++)x2+=X[i*N+k]*X[k*N+j];M[i*N+j]=(i==j?l[i]*(l[i]+1)-s*(s+1):0)-c*c*x2+2*c*s*X[i*N+j];}
  for(int sw=0;sw<60;sw++){R off=0;for(int p=0;p<N;p++)for(int q=p+1;q<N;q++){R g=M[p*N+q];off+=g*g;if(g==0)continue;R th=(M[q*N+q]-M[p*N+p])/(2*g);R t=(th>=0?1:-1)/(fabsl(th)+sqrtl(th*th+1));R co=1/sqrtl(t*t+1),si=t*co;for(int k=0;k<N;k++){R x=M[k*N+p],y=M[k*N+q];M[k*N+p]=co*x-si*y;M[k*N+q]=si*x+co*y;}for(int k=0;k<N;k++){R x=M[p*N+k],y=M[q*N+k];M[p*N+k]=co*x-si*y;M[q*N+k]=si*x+co*y;}}if(off<1e-36L)break;}
  std::vector<R>e(N);for(int i=0;i<N;i++)e[i]=M[i*N+i];std::sort(e.begin(),e.end());return e[(tj-t0)/2]+c*c-2*m*c;}
struct Amp{R G,D;};
Amp amp(R lam,R m,R w){ R k0=w*a*a-a*m; auto K=[&](C r){return w*r*r+k0;};
  auto ser=[&](R r0,R sg,C h,C&f,C&u){R K0=w*r0*r0+k0,K1=2*w*r0,K2=w;C un1=0,un2=0,fn=1,hp=1;f=0;u=0;for(int n=0;n<160;n++){C fnn=n==0?C(1):lam*un1/(R)n;C un=(lam*fnn-(R)n*un1+(R)2*I*(K1*un1+K2*un2))/(sg*d*(2*n+1)-(R)2*I*K0);f+=fnn*hp;u+=un*hp;hp*=h;un2=un1;un1=un;if(n>20&&std::abs(un*hp)<1e-21L*std::abs(u))break;}};
  C f,u,fr,ur;ser(rp,1,-d,f,u);ser(rm,-1,d,fr,ur);
  // singular solution at r-: u=s^rho sum v_n s^n, f=s^(rho+1) sum g_n s^n
  R Km=w*rm*rm+k0,K1=2*w*rm,K2=w;C rho=C(-0.5L,-Km/d),v1=0,v2=0,us=0,fs=0;R sp=1;
  for(int n=0;n<160;n++){C g=n==0?C(0):lam*v1/(rho+(R)n);C v;if(n==0)v=1;else v=(lam*g-(rho+(R)n)*v1+(R)2*I*(K1*v1+K2*v2))/((R)(-2*n)*d);
    // Delta u' = lam f -(Delta'/2-2iK)u, Delta=-2 d s+s^2
    us+=v*sp;fs+=g*sp;sp*=d;v2=v1;v1=v;if(n>20&&std::abs(v*sp)<1e-21L*std::abs(us))break;}
  C A=(f*us-u*fs)/(fr*us-ur*fs);
  C F,U;ser(rp,1,I*d,F,U);C r=rp+I*d;R Y=45/w;
  auto rhs=[&](C r,C f,C u,C&df,C&du){C D=(r-rp)*(r-rm);df=lam*u;du=(lam*f-(r-(R)1-(R)2*I*K(r))*u)/D;};
  R y=d;while(y<Y){R h=std::min((R)0.06L*y,(R)0.12L/(w*(1+2/y)+1e-30L));if(y+h>Y)h=Y-y;C H=I*h,k1f,k1u,k2f,k2u,k3f,k3u,k4f,k4u,k5f,k5u,k6f,k6u;
    // RK of order 5 (Butcher)
    rhs(r,F,U,k1f,k1u);rhs(r+H/(R)4,F+H*k1f/(R)4,U+H*k1u/(R)4,k2f,k2u);rhs(r+H/(R)4,F+H*(k1f+k2f)/(R)8,U+H*(k1u+k2u)/(R)8,k3f,k3u);
    rhs(r+H/(R)2,F-H*k2f/(R)2+H*k3f,U-H*k2u/(R)2+H*k3u,k4f,k4u);rhs(r+H*(R)0.75L,F+H*((R)3*k1f+(R)9*k4f)/(R)16,U+H*((R)3*k1u+(R)9*k4u)/(R)16,k5f,k5u);
    rhs(r+H,F+H*((R)-3*k1f+(R)2*k2f+(R)12*k3f-(R)12*k4f+(R)8*k5f)/(R)7,U+H*((R)-3*k1u+(R)2*k2u+(R)12*k3u-(R)12*k4u+(R)8*k5u)/(R)7,k6f,k6u);
    F+=H*((R)7*k1f+(R)32*k3f+(R)12*k4f+(R)32*k5f+(R)7*k6f)/(R)90;U+=H*((R)7*k1u+(R)32*k3u+(R)12*k4u+(R)32*k5u+(R)7*k6u)/(R)90;r+=H;y+=h;}
  C b1=0,b2=0,b3=0,sum=0,rn=1;for(int n=0;n<24;n++){C an=n==0?C(1):-lam*b1/(R)n;C b=(-(R)n*b1+((R)(2*n-1)-(R)2*I*k0)*b2-cc*(R)(n-1)*b3-lam*an)/((R)2*I*w);sum+=an*rn;rn/=r;b3=b2;b2=b1;b1=b;}
  C Fi=F/sum;return{1/std::norm(Fi),std::norm(A)/std::norm(Fi)};}
int main(int c,char**v){
  if(c<4)return 2;
  std::string md=v[1];
  if(md!="g"){
    if(c<5)return 2;
    int tj=atoi(v[4]);
    if(tj<1||tj>15||tj%2==0)return 2;
    if(md=="a"){
      if(c<7)return 2;
      int tm=atoi(v[5]);
      if(tm < -tj||tm>tj||tm%2==0)return 2;
    }else if(c>5&&(atoi(v[5])<2||atoi(v[5])>64))return 2;
  }
  R dd=atof(v[2]),al=atof(v[3]);d=dd;a=al*dd;Q=sqrtl(1-d*d-a*a);cc=a*a+Q*Q;rp=1+d;rm=1-d;R Op=a/(rp*rp+a*a),Om=a/(rm*rm+a*a),km=d/(rm*rm+a*a);
  if(md=="g"){for(int tm:{1,-1})for(R s:{0.3L,1.0L,2.0L}){R w=s*d,m=tm/2.0L,x=s-m*al;Amp A=amp(sqrtl(lam2(1,tm,w)),m,w);printf("d=%Lg al=%Lg m=%+.1Lf s=%Lg  Gamma/[4d^4 s^2(x^2+1/4)]=%.7Lf  |f(r-)|^2=%.7Lf\n",d,al,m,s,A.G/(4*d*d*d*d*s*s*(x*x+0.25L)),A.D/A.G);}return 0;}
  if(md=="a"){R w=atof(v[6]),m=atoi(v[5])/2.0L;Amp A=amp(sqrtl(lam2(atoi(v[4]),atoi(v[5]),w)),m,w);printf("nu.cpp G=%.8Lf D=%.8Lf\n",A.G,A.D);return 0;}
  int tjm=atoi(v[4]),ng=c>5?atoi(v[5]):10;R x[64],wt[64];for(int i=0;i<ng;i++){R z=cosl(PI*(i+0.75L)/(ng+0.5L)),pp;for(int it=0;it<50;it++){R p0=1,p1=z;for(int k=2;k<=ng;k++){R p2=((2*k-1)*z*p1-(k-1)*p0)/k;p0=p1;p1=p2;}pp=ng*(z*p1-p0)/(z*z-1);R dz=p1/pp;z-=dz;if(fabsl(dz)<1e-18L)break;}x[i]=z;wt[i]=2/((1-z*z)*pp*pp);}
  R T=0;for(int tj=1;tj<=tjm;tj+=2){R Tj=0;for(int tm=-tj;tm<=tj;tm+=2){R m=tm/2.0L;std::vector<R>b={0};if(m*Op>0)b.push_back(m*Op);if(m*Om>0)b.push_back(m*Om);R top=std::max((R)0,m*Om);for(R q:{0.3L,1.0L,2.2L,4.0L,6.5L})b.push_back(top+q*km);std::sort(b.begin(),b.end());
    for(size_t k=0;k+1<b.size();k++){R l=b[k],h=b[k+1];if(h-l<1e-15L)continue;for(int i=0;i<ng;i++){R w=(l+h)/2+(h-l)/2*x[i];Amp A=amp(sqrtl(lam2(tj,tm,w)),m,w);R p=w-m*Om,nf=1/(expl(2*PI*p/km)+1);Tj+=wt[i]*(h-l)/2*(-p)*(A.D-(1-nf)*A.G);}}}T+=Tj;if(c>6)printf("  2j=%d contribution %.6Le\n",tj,Tj/(4*PI*PI*(rm*rm+a*a)));}
  T/=4*PI*PI*(rm*rm+a*a);R b=al/2,Fn=b*b*b*b*b*b/60+b*b*b*b/48-17*b*b/960-(31.0L/8064+7.0L/3840);printf("d=%Lg al=%Lg Q=%.8Lf a=%.6Lf T_nu(1 Weyl)=%.8Le C=%.6Le  pi^2T/d^6=%.7Lf  law=%.7Lf\n",d,al,Q,a,T,T/(km*km),PI*PI*T/powl(d,6),Fn);}
