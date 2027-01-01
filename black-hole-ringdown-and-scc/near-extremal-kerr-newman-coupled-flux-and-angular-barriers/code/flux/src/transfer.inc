// Local (pole / equator / any theta) inner-horizon flux of the exact coupled KN system at finite d.  Uses the Sys<C> implementation (coupr_head.inc).
// E(theta)=p[Gamma_D-(1+n(p))Gamma_U]; Gamma_U uses the regular parts of the OUTGOING solution at r_+ and r_- (continued through the upper half plane).
#include "coupr_head.inc"
typedef Sys<C> SY; typedef Mat<C> M;
struct Out{R E[16],GU[16];R dev;};
static R seed(int m,int s,R c){int P=std::abs(m+s),Q=std::abs(m-s);R f=1;for(int i=1;i<=P+Q+1;i++)f*=i;for(int i=1;i<=P;i++)f/=i;for(int i=1;i<=Q;i++)f/=i;f/=powl(2,P+Q);return sqrtl(f)*powl(1-c,P/(R)2)*powl(1+c,Q/(R)2);}
static std::vector<R> basis(const std::vector<int>&L,int m,int s,R c){int n=L.size();std::vector<R>y(n);auto dg=[&](int i){R l=L[i];return -(R)m*s/(l*(l+1));};auto od=[&](int i){R k=L[i]+1;return sqrtl((k*k-m*m)*(k*k-s*s)/(4*k*k-1))/k;};y[0]=seed(m,s,c);for(int i=0;i+1<n;i++)y[i+1]=((c-dg(i))*y[i]-(i?od(i-1)*y[i-1]:0))/od(i);return y;}
struct Y4{M A,K,B,S;};
static void orth(Y4&y,R sc){int nc=y.A.m;auto dot=[&](int i,int j){C t=0;for(int k=0;k<y.A.n;k++)t+=std::conj(y.A(k,i))*y.A(k,j)+sc*sc*std::conj(y.S(k,i))*y.S(k,j);for(int k=0;k<y.K.n;k++)t+=std::conj(y.K(k,i))*y.K(k,j)+sc*sc*std::conj(y.B(k,i))*y.B(k,j);return t;};
  auto ax=[&](int j,int i,C f){for(int k=0;k<y.A.n;k++){y.A(k,j)-=f*y.A(k,i);y.S(k,j)-=f*y.S(k,i);}for(int k=0;k<y.K.n;k++){y.K(k,j)-=f*y.K(k,i);y.B(k,j)-=f*y.B(k,i);}};
  auto scl=[&](int j,R f){for(int k=0;k<y.A.n;k++){y.A(k,j)*=f;y.S(k,j)*=f;}for(int k=0;k<y.K.n;k++){y.K(k,j)*=f;y.B(k,j)*=f;}};
  for(int j=0;j<nc;j++){for(int rep=0;rep<2;rep++)for(int i=0;i<j;i++)ax(j,i,dot(i,j));scl(j,1/sqrtl(dot(j,j).real()));}}
static M mul(const M&a,const M&b){M o(a.n,b.m);for(int i=0;i<a.n;i++)for(int k=0;k<a.m;k++){C f=a(i,k);for(int j=0;j<b.m;j++)o(i,j)+=f*b(k,j);}return o;}
static Out local(R a,R Q,int m,R w,int hi,const std::vector<R>&cs){SY S(a,Q,m,w,1,hi,getenv("NT")?atoi(getenv("NT")):0);int n1=S.n1,n2=S.n2,nc=n1+n2;M Dm,Jm;S.maps(Dm,Jm);
  R d=S.d.real(),rp=S.rp.real(),rm=S.rm.real(),Ap=S.Ap.real(),Am=S.Am.real(),q=w-m*a/Ap,p=w-m*a/Am,Kp=Ap*q,Km=Am*p;
  R fp=1/(Ap*(4*d*d+4*Kp*Kp)*q*q),fm=1/(Am*(4*d*d+4*Km*Km)*p*p),ifi=4*w*w*w*w,Xx=PI*Kp/d,Zz=PI*Km/d,c02=(q/p)*expm1l(-2*Xx)/expm1l(-2*Zz);
  auto wt=[&](int i){return i<n2?(R)0.25:Q*Q;};
  auto mk=[&](bool sg){Y4 y{M(n2,nc),M(n1,nc),M(n1,nc),M(n2,nc)};if(!sg){for(int i=0;i<n2;i++)y.A(i,i)=1;for(int i=0;i<n1;i++)y.K(i,n2+i)=1;}else{for(int i=0;i<n1;i++)y.B(i,i)=1;for(int i=0;i<n2;i++)y.S(i,n1+i)=1;}return y;};
  R y0=(R)0.6*d;if(getenv("SAFE"))y0=std::min(y0,rm*strtold(getenv("SAFE"),0));{R w0=std::abs(w);while(y0*(4*w0+S.lam*S.lam+4)/(2*d)>9)y0*=0.8L;}
  auto regpart=[&](const Y4&y,R rh){Y4 r=mk(false),s=mk(true);S.run(r.A,r.K,r.B,r.S,C(rh),I*y0,1);S.run(s.A,s.K,s.B,s.S,C(rh),I*y0,2);M F(2*nc,2*nc),G(2*nc,nc);auto put=[&](M&X,int c,const Y4&z,int k){for(int i=0;i<n2;i++)X(i,c)=z.A(i,k);for(int i=0;i<n1;i++)X(n2+i,c)=z.K(i,k);for(int i=0;i<n1;i++)X(nc+i,c)=z.B(i,k)*d;for(int i=0;i<n2;i++)X(nc+n1+i,c)=z.S(i,k)*d;};for(int k=0;k<nc;k++){put(F,k,r,k);put(F,nc+k,s,k);put(G,k,y,k);}M X=SY::solve(F,G);M o(nc,nc);for(int i=0;i<nc;i++)for(int k=0;k<nc;k++)o(i,k)=X(i,k);return o;};
  Y4 y=mk(true);R Y=std::max((R)22,(S.lam*S.lam+4*std::fabs(a*m))/4)/w,cur=Y;
  while(cur>y0){C r=rp+I*cur;R st=std::min((R)0.42*cur,(R)9/S.rate(r));if(cur-st<y0)st=cur-y0;S.run(y.A,y.K,y.B,y.S,r,-I*st,0);cur-=st;orth(y,std::max(cur,(R)1e-300));}
  M Rp=regpart(y,rp);R x=rp;while(x>rm){C r=x+I*y0;R st=std::min((R)0.45*std::min(std::abs(r-rp),std::abs(r-rm)),(R)9/S.rate(r));if(getenv("SAFE"))st=std::min(st,(R)0.32*x);if(x-st<rm)st=x-rm;S.run(y.A,y.K,y.B,y.S,r,C(-st),0);x-=st;}
  M Rm=regpart(y,rm);M Id(nc,nc);for(int i=0;i<nc;i++)Id(i,i)=1;M Ji=SY::solve(Jm,Id);
  // horizon start block: columns are pure-l, rows X-eigenbasis
  M H(nc,nc);for(int i=0;i<n2;i++)for(int j=0;j<n2;j++)H(j,i)=S.U2[i*n2+j];for(int i=0;i<n1;i++)for(int j=0;j<n1;j++)H(n2+j,n2+i)=S.U1[i*n1+j];
  M HJ=mul(H,Ji),TD=mul(Dm,Ji),TU=mul(Rm,SY::solve(Rp,HJ));
  Out o;R dev=0,nr=0;for(int i=0;i<nc;i++)for(int k=0;k<nc;k++){C u=0,v=0;for(int j=0;j<nc;j++){u+=std::conj(Rm(j,i))*Rm(j,k)*wt(j);v+=std::conj(Rp(j,i))*Rp(j,k)*wt(j);}u*=fm;v*=fp*c02;dev=std::max(dev,std::abs(u-v));nr=std::max(nr,std::abs(u));}o.dev=dev/nr;
  R X2=2*PI*Km/d,opn=-1/expm1l(-X2);
  auto dens=[&](const M&T,R c)->R{R t=0;if(c>1.5){for(int j=0;j<nc;j++)for(int i=0;i<nc;i++)t+=std::norm(T(i,j))*wt(i)/wt(j);return t;}
    auto b1=basis(S.L1,m,1,c),b2=basis(S.L2,m,2,c);std::vector<R>e1(n1,0),e2(n2,0);for(int k=0;k<n1;k++)for(int i=0;i<n1;i++)e1[k]+=b1[i]*S.U1[i*n1+k];for(int k=0;k<n2;k++)for(int i=0;i<n2;i++)e2[k]+=b2[i]*S.U2[i*n2+k];
    for(int j=0;j<nc;j++){C A=0,K=0;for(int k=0;k<n2;k++)A+=T(k,j)*e2[k];for(int k=0;k<n1;k++)K+=T(n2+k,j)*e1[k];t+=(std::norm(A)/4+Q*Q*std::norm(K))/wt(j);}return t;};
  for(size_t z=0;z<cs.size();z++){R gd,gu;if(cs[z]>1.5){gd=dens(TD,2);gu=dens(TU,2);}else{gd=(dens(TD,cs[z])+dens(TD,-cs[z]))/2;gu=(dens(TU,cs[z])+dens(TU,-cs[z]))/2;}gd*=fm*ifi*p/w;gu*=fm/c02*ifi*q/w;o.GU[z]=gu;o.E[z]=p*(gd-opn*gu);}
  return o;}
