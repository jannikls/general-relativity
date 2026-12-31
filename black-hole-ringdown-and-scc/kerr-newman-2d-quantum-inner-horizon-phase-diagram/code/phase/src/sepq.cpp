// Separable neutral fields on Kerr-Newman (M=1). s=0 exact scalar; s=1,2 Dudley-Finley (exact Teukolsky only at Q=0).
// One-solution flux formula: E=(p q/w) J^{-1}[ (p/q)D-(1+n)P ], from the solution regular at the future outer horizon.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
#ifdef DBL
typedef double R;
#else
typedef long double R;
#endif
typedef std::complex<R> C; const C I(0,1); const R PI=std::acos((R)-1); const int NT=70;
struct Rad{ R w,k0,c,d,rp,rm; int s; R Qe; // K=w r^2+k0, Delta=r^2-2r+c
  C Kf(C r)const{return w*r*r+k0;} C De(C r)const{return (r-rp)*(r-rm);}
  void co(C r,C&D0,C&D1,C&p0,C&p1,C&p2,C&c0,C&c1)const{D0=De(r);D1=(R)2.0*r-(R)2.0;R u=1-s;p0=u*D1-(R)2.0*I*Kf(r);p1=2*u-(R)4.0*I*w*r;p2=-(R)2.0*I*w;c1=(R)2.0*I*w*(R)(2*s-1);c0=c1*r-Qe+(R)(s*(s-1));}
  void step(C&u,C&v,C r,C h)const{C D0,D1,p0,p1,p2,c0,c1;co(r,D0,D1,p0,p1,p2,c0,c1);C a[NT+3];a[0]=u;a[1]=v;C S=a[0]+a[1]*h,V=a[1],hp=h;int sm=0;
    for(int n=0;n<NT;n++){C t=D1*(R)((n+1)*n)*a[n+1]+p0*(R)(n+1)*a[n+1]+((R)(n*(n-1))+p1*(R)n+c0)*a[n];if(n)t+=(p2*(R)(n-1)+c1)*a[n-1];
      a[n+2]=-t/(D0*(R)((n+2)*(n+1)));V+=(R)(n+2)*a[n+2]*hp;hp*=h;C q=a[n+2]*hp;S+=q;if(std::abs(q)<(R)1e-21*std::abs(S))sm++;else sm=0;if(sm>4)break;}
    u=S;v=V;}
  void frob(C&u,C&v,R r0,C h,bool sing)const{C D0,D1,p0,p1,p2,c0,c1;co(r0,D0,D1,p0,p1,p2,c0,c1);C rho=sing?(R)1.0-p0/D1:C(0);C a[NT+2];a[0]=1;C S=1,V=rho/h,hp=1;
    for(int n=0;n<NT;n++){C e=(R)n+rho;C t=(e*(e-(R)1.0)+p1*e+c0)*a[n];if(n)t+=(p2*(e-(R)1.0)+c1)*a[n-1];C e1=e+(R)1.0;a[n+1]=-t/(e1*(D1*e+p0));V+=e1*a[n+1]*hp;hp*=h;S+=a[n+1]*hp;}
    u=S;v=V;}
  R rate(C r)const{R D=std::abs(De(r));return 2*std::abs(Kf(r))/D+std::sqrt(std::fabs(Qe)+1)/std::sqrt(D);}
  // returns |reg coefficient at r_-|^2 (D), |A_inf|^2 (J)
  void solve(R&D,R&J)const{C u,v;R h0=std::min((R)0.4*2*d,(R)0.4*rp);
    {R lim=6/((2*std::fabs(w*rp*rp+k0)+std::fabs(w)*rp*2)/ (2*d)/h0*(R)1.0+std::sqrt(std::fabs(Qe)+1)/std::sqrt(2*d*h0));(void)lim;}
    // interior
    {R h=h0; while(h*(std::fabs(4*w*rp)/(2*d)+(std::fabs(Qe)+4)/(2*d))>12)h/=2; frob(u,v,rp,-h,false);R r=rp-h;R hm=(R)0.4*std::min(2*d,rm);while(hm*(std::fabs(4*w*rm)/(2*d)+(std::fabs(Qe)+4)/(2*d))>12)hm/=2;R re=rm+hm;
      while(r>re){R st=std::min((R)(R)0.5*std::min(rp-r,r-rm),(R)9/rate(r));if(r-st<re)st=r-re;step(u,v,r,-st);r-=st;}
      C a,ap,b,bp;frob(a,ap,rm,hm,false);frob(b,bp,rm,hm,true);C W=a*bp-ap*b;D=std::norm((u*bp-v*b)/W);}
    // exterior along r_+ + i y
    {R h=h0; while(h*(std::fabs(4*w*rp)/(2*d)+(std::fabs(Qe)+4)/(2*d))>12)h/=2; frob(u,v,rp,I*h,false);R y=h;R Y=std::max((R)30,(std::fabs(Qe)+4*std::fabs(k0))/4)/w;
      while(y<Y){C r=C(rp,y);R st=std::min((R)(R)0.45*y,(R)6/rate(r));if(y+st>Y)st=Y-y;step(u,v,r,I*st);y+=st;}
      C r=C(rp,Y);C b[80];b[0]=1;C S=1,ri=(R)1.0/r,rp1=1;R last=(R)1e30;for(int n=1;n<78;n++){auto e=[&](int k){return (R)(2*s-1-k);};R u1=1-s;C t=b[n-1]*(e(n-1)*(e(n-1)-1)+2*u1*e(n-1)-Qe+(R)(s*(s-1)));
        if(n>1)t+=b[n-2]*(-2*e(n-2)*(e(n-2)-1)-(2*u1+(R)2.0*I*k0)*e(n-2));if(n>2)t+=b[n-3]*c*e(n-3)*(e(n-3)-1);b[n]=-t/((R)2.0*I*w*(R)n);rp1*=ri;C q=b[n]*rp1;R aq=std::abs(q);if(n>40&&aq>last)break;last=aq;S+=q;}
      C pw=1;for(int k=0;k<abs(2*s-1);k++)pw*=(2*s-1>0?r:(R)1.0/r);J=std::norm(u/(pw*S));}
  }
};
static R nb(R x){if(x>600)return 0;if(x<-600)return -1;return 1/std::expm1(x);}
struct Geo{R a,Q,d,rp,rm,Ap,Am,Op,Om,kp,km;Geo(R a_,R Q_){a=a_;Q=Q_;d=std::sqrt(1-a*a-Q*Q);rp=1+d;rm=(a*a+Q*Q)/rp;Ap=rp*rp+a*a;Am=rm*rm+a*a;Op=a/Ap;Om=a/Am;kp=d/Ap;km=d/Am;}};
static R Emode(const Geo&g,int s,int m,R w,R Qe,R*Gam=nullptr){Rad B;B.w=w;B.k0=w*g.a*g.a-g.a*m;B.c=g.a*g.a+g.Q*g.Q;B.d=g.d;B.rp=g.rp;B.rm=g.rm;B.s=s;B.Qe=Qe;R D,J;B.solve(D,J);R q=w-m*g.Op,p=w-m*g.Om,Kp=g.Ap*q,Km=g.Am*p,D2=4*g.d*g.d;
  R fp,fm,fi; if(s==0){fp=g.Ap;fm=g.Am;fi=1;}else if(s==1){fp=1/(Kp*q);fm=1/(Km*p);fi=1/(w*w);}else{fp=1/(Kp*q*(D2+4*Kp*Kp));fm=1/(Km*p*(D2+4*Km*Km));fi=1/(4*w*w*w*w);}
  R P=fp,DD=D*fm,JJ=J*fi;R n=nb(2*PI*p/g.km);if(Gam)*Gam=q/w*P/JJ;return (p*q/w)/JJ*((p/q)*DD-(1+n)*P);}
// spin-weighted spheroidal: symmetric pentadiagonal in spherical basis; Jacobi via tridiagonal QL replaced by simple Householder-free Jacobi for modest N
static void eig(int N,std::vector<R>&A,std::vector<R>&V){V.assign(N*N,0);for(int i=0;i<N;i++)V[i*N+i]=1;for(int sw=0;sw<60;sw++){R off=0;for(int i=0;i<N;i++)for(int j=0;j<i;j++)off+=A[i*N+j]*A[i*N+j];if(off<(R)1e-34)break;
  for(int p=0;p<N;p++)for(int q=p+1;q<N;q++){R apq=A[p*N+q];if(std::fabs(apq)<(R)1e-24)continue;R th=(A[q*N+q]-A[p*N+p])/(2*apq);R t=(th>=0?1:-1)/(std::fabs(th)+std::sqrt(th*th+1));R c=1/std::sqrt(t*t+1),s=t*c;
   for(int k=0;k<N;k++){R x=A[k*N+p],y=A[k*N+q];A[k*N+p]=c*x-s*y;A[k*N+q]=s*x+c*y;}for(int k=0;k<N;k++){R x=A[p*N+k],y=A[q*N+k];A[p*N+k]=c*x-s*y;A[q*N+k]=s*x+c*y;}
   for(int k=0;k<N;k++){R x=V[k*N+p],y=V[k*N+q];V[k*N+p]=c*x-s*y;V[k*N+q]=s*x+c*y;}}}}
// spin-weighted spherical harmonic (theta part, unit norm in dx) via three-term recursion in l from l0
static void sYl(int s,int m,R x,int l0,int N,std::vector<R>&f){f.assign(N,0);int p=abs(m+s),q=abs(m-s);// l0=max(|m|,|s|)
  // l0 function ~ (1-x)^{|m+s|/2}(1+x)^{|m-s|/2}
  R ln=0;{R al=p,be=q;ln=(R)0.5*(std::lgamma(al+be+2)-std::lgamma(al+1)-std::lgamma(be+1)-(al+be+1)*std::log((R)2.0));}
  R v=((p&&x>=1)||(q&&x<=-1))?0:std::exp(ln+(p?(R)0.5*p*std::log(1-x):0)+(q?(R)0.5*q*std::log(1+x):0));auto b=[&](R l){return std::sqrt((l*l-m*m)*(l*l-s*s)/(4*l*l-1))/l;};R prev=0,cur=v;
  for(int i=0;i<N;i++){R l=l0+i;f[i]=cur;R dg=l>0?-(R)m*s/(l*(l+1)):0;R nx=((x-dg)*cur-(l>l0?b(l):0)*prev)/b(l+1);prev=cur;cur=nx;}}
static void gl(int n,std::vector<R>&x,std::vector<R>&w){x.resize(n);w.resize(n);for(int i=0;i<n;i++){R z=std::cos(PI*(i+(R)0.75)/(n+(R)0.5)),pp=1;for(int k=0;k<100;k++){R a=1,b=0;for(int j=0;j<n;j++){R c=b;b=a;a=((2*j+1)*z*b-j*c)/(j+1);}pp=n*(z*a-b)/(z*z-1);R dz=a/pp;z-=dz;if(std::fabs(dz)<(R)1e-19)break;}x[i]=z;w[i]=2/((1-z*z)*pp*pp);}}
int main(int c,char**v){ // flux s a Q lextra tol nodes threads  -> C at pole x=1(both), equator, average
  if(c<4)return 2;
  int s=atoi(v[1]);R a=(R)strtold(v[2],0),Q=(R)strtold(v[3],0);R tol=c>4?(R)strtold(v[4],0):(R)1e-9;int nn=c>5?atoi(v[5]):24;int thr=c>6?atoi(v[6]):1;
  Geo g(a,Q);std::vector<R>gx,gw;gl(nn,gx,gw);R pole=0,eq=0,av=0;R pre=(s==0?(R)1.0:(R)1.0)/(4*PI*PI*g.Am)/(g.km*g.km);if(s==0)pre=(R)1.0/(4*PI*PI*g.Am)/(g.km*g.km);
  // for s>0: S_{+}^2+S_{-}^2 over w>0 (two helicities); average uses 2*1/2
  int small=0;int mlast=0;int mmax=c>7?atoi(v[7]):400;int lmaxused=0;
  for(int am=0;am<=mmax;am++){R tp=0,te=0,ta=0;for(int sg=(am?-1:1);sg<=1;sg+=2){int m=sg*am;R W=std::max((R)0,m*g.Om)+7*g.km;// pieces
      std::vector<R>cu={0};R e1=m*g.Op,e2=m*g.Om;W=std::max((R)0,e2)+(R)6.5*g.km;if(e1>0)cu.push_back(e1);if(e2>0){cu.push_back(e2);int k=std::min(14,(int)std::ceil((e2-e1)/(2*g.km)));for(int i=1;i<k;i++)cu.push_back(e1+(e2-e1)*i/k);}for(double z:{0.12,0.25,0.4,0.55,0.75,1.0,1.35,1.8,2.5,3.5,5.,7.,10.,14.,20.,28.,40.,56.,80.,110.,150.,200.,300.,450.,700.,1000.})if(z<W)cu.push_back((R)z);for(int i=1;i<=3;i++)cu.push_back(std::max((R)0,e2)+(R)6.5*g.km*i/3);std::sort(cu.begin(),cu.end());std::vector<R>cut={0};for(R z:cu)if(z>cut.back()+(R)0.03*std::min((R)1,g.km))cut.push_back(z);cut.back()=W;
      int np=(int)cut.size()-1;std::vector<R>T(np*nn*3,0);int lm=0;
      for(int id=0;id<np*nn;id++){int i=id/nn,j=id%nn;R A=cut[i],Bb=cut[i+1];R w=(R)0.5*(A+Bb)+(R)0.5*(Bb-A)*gx[j],ww=(R)0.5*(Bb-A)*gw[j];if(w<=0)continue;int l0=std::max(abs(m),s);R cc=a*w;int N=std::min(260,(int)(24+2*std::fabs(cc)));
        int cap=400;R sp=0,se=0,sa=0;int sm=0;std::vector<R>M,V,f1,f0,fm;std::vector<int>ix;
        auto build=[&](int NN){N=NN;M.assign(N*N,0);std::vector<R>dg(N+1),od(N+2);for(int k=0;k<=N;k++){R l=l0+k;dg[k]=l>0?-(R)m*s/(l*(l+1)):0;}for(int k=0;k<=N+1;k++){R l=l0+k;od[k]=l>l0?std::sqrt((l*l-m*m)*(l*l-s*s)/(4*l*l-1))/l:0;}
          for(int k=0;k<N;k++){R l=l0+k;M[k*N+k]=l*(l+1)+2*s*cc*dg[k]-cc*cc*(dg[k]*dg[k]+od[k]*od[k]+od[k+1]*od[k+1]);if(k+1<N){R t=2*s*cc*od[k+1]-cc*cc*od[k+1]*(dg[k]+dg[k+1]);M[k*N+k+1]=M[(k+1)*N+k]=t;}if(k+2<N){R t=-cc*cc*od[k+1]*od[k+2];M[k*N+k+2]=M[(k+2)*N+k]=t;}}
          if(cc!=0)eig(N,M,V);else{V.assign(N*N,0);for(int k=0;k<N;k++)V[k*N+k]=1;}ix.resize(N);for(int k=0;k<N;k++)ix[k]=k;std::sort(ix.begin(),ix.end(),[&](int p,int q){return M[p*N+p]<M[q*N+q];});sYl(s,m,(R)1.0,l0,N,f1);sYl(s,m,(R)0.0,l0,N,f0);sYl(s,m,-(R)1.0,l0,N,fm);};
        build(N);R big=0;
        for(int k=0;k<cap;k++){if(k>N-10-(int)std::fabs(cc)/2){ if(N>=300)break;build(std::min(300,N*2));}
          int j2=ix[k];R Qe=M[j2*N+j2]+cc*cc-2*m*cc;R E=Emode(g,s,m,w,Qe);R y1=0,y0=0,ym=0;for(int t=0;t<N;t++){y1+=V[t*N+j2]*f1[t];y0+=V[t*N+j2]*f0[t];ym+=V[t*N+j2]*fm[t];}
          if(!std::isfinite((double)E)){fprintf(stderr,"nan s%d m%d l%d w%.6Lf\n",s,m,l0+k,(long double)w);std::exit(2);}
          // pole average of +-s : S_+^2(1)+S_-^2(1), S_-(x)=S_+(-x) up to sign under m->-m ; for density use both ends via m sum
          R sp1=(s==0)?y1*y1:(y1*y1+ym*ym);R se1=(s==0)?y0*y0:2*y0*y0;R sa1=(s==0)?(R)0.5:(R)1.0;sp+=E*sp1;se+=E*se1;sa+=E*sa1;big=std::max(big,std::fabs(sa));if(std::fabs(E)<=(R)1e-3*tol*big*(R)1.0)sm++;else sm=0;lm=std::max(lm,l0+k);if(sm>=3)break;}
        T[id*3]=sp*ww;T[id*3+1]=se*ww;T[id*3+2]=sa*ww;}
      lmaxused=std::max(lmaxused,lm);for(int id=0;id<np*nn;id++){tp+=T[id*3];te+=T[id*3+1];ta+=T[id*3+2];}}
    pole+=tp;eq+=te;av+=ta;mlast=am;if(am>3+s&&std::fabs(ta)<tol*std::fabs(av)+0*tol&&std::fabs(te)<tol*std::fabs(eq)+tol*std::fabs(av))small++;else small=0;if(small>=2)break;if(a==0)break;}
  if(a==0){// use m=0 only with (2l+1): handled by separate path
    pole=eq=av=0;R W=7*g.km;std::vector<R>cu={0};for(double z:{0.06,0.12,0.18,0.25,0.32,0.4,0.48,0.56,0.65,0.75,0.86,1.0,1.17,1.35,1.55,1.8,2.1,2.5,3.0,3.5,4.2,5.,6.,7.,8.5,10.,12.,14.,17.,20.,24.,28.,34.,40.,56.,80.,110.,150.,200.})if(z<W*0.98)cu.push_back((R)z);cu.push_back(W);int npp=cu.size()-1;
    for(int i=0;i<npp;i++)for(int j=0;j<nn;j++){R w=(R)0.5*(cu[i]+cu[i+1])+(R)0.5*(cu[i+1]-cu[i])*gx[j],ww=(R)0.5*(cu[i+1]-cu[i])*gw[j];R sa=0;R big=0;int sm=0;for(int l=s;l<400;l++){R E=(2*l+1)*Emode(g,s,0,w,l*(l+(R)1.0))*(s?(R)1.0:(R)0.5);sa+=E;big=std::max(big,std::fabs(sa));if(std::fabs(E)<(R)1e-3*tol*big)sm++;else sm=0;if(sm>=3)break;}av+=sa*ww;}
    pole=eq=av;}
  if(!std::isfinite(pole)||!std::isfinite(eq)||!std::isfinite(av))return 2;
  printf("s=%d a=%.10Lg Q=%.12Lg pole=%.12Le eq=%.12Le avg=%.12Le lmax=%d mlast=%d\n",s,(long double)a,(long double)Q,(long double)(pole*pre),(long double)(eq*pre),(long double)(av*pre),lmaxused,mlast);
}
