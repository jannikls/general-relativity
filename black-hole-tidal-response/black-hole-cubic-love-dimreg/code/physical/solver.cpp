// Independent Laurent solver for static point-mass + tides in d=4+h. Written from the
// reduced action  sqrt(g)[R - k(dP)^2 + (1/4)e^{2kP}F^2].
// Fields: SO(h)-invariant tensors on R^{3+h}; base coords (u=log x, zeta, zetabar, z), fibre S^{h-1}.
#ifdef MODULAR
#include "mod.hpp"
#else
#include "scal.hpp"
#endif
using std::vector;using std::string;using std::map;
static int cap=1;                 // number of mass orders kept
static const int NZ=22;
static int NMASK=8;               // nilpotent masks in use
static S sS;                      // s=1+h
static S Wt[8];                   // exponent weight per mask
typedef vector<S> Ser;
static Ser smul(const Ser&a,const Ser&b){int n=std::min(cap,(int)(a.size()+b.size())-1);Ser r(n);
  for(int i=0;i<(int)a.size()&&i<n;i++){if(exact0(a[i]))continue;for(int j=0;j<(int)b.size()&&i+j<n;j++){if(exact0(b[j]))continue;r[i+j]=r[i+j]+a[i]*b[j];}}return r;}
static void sadd(Ser&a,const Ser&b,bool neg=false){if(a.size()<b.size())a.resize(b.size());for(size_t i=0;i<b.size();i++)a[i]=neg?a[i]-b[i]:a[i]+b[i];}
struct E{ Ser d[8]; unsigned has=0; };
static E ec(const Ser&s){E e;e.d[0]=s;e.has=1;return e;}
static E ec(const S&s){E e;if(!exact0(s)){e.d[0]=Ser(1,s);e.has=1;}return e;}
static E operator+(const E&a,const E&b){E r=a;for(int m=0;m<NMASK;m++)if(b.has>>m&1){if(r.has>>m&1)sadd(r.d[m],b.d[m]);else r.d[m]=b.d[m];}r.has|=b.has;return r;}
static E operator-(const E&b){E r;r.has=b.has;for(int m=0;m<NMASK;m++)if(b.has>>m&1){r.d[m]=b.d[m];for(auto&x:r.d[m])x=-x;}return r;}
static E operator-(const E&a,const E&b){E r=a;for(int m=0;m<NMASK;m++)if(b.has>>m&1){if(r.has>>m&1)sadd(r.d[m],b.d[m],true);else{r.d[m]=b.d[m];for(auto&x:r.d[m])x=-x;}}r.has|=b.has;return r;}
static E operator*(const E&a,const E&b){E r;for(int m=0;m<NMASK;m++)if(a.has>>m&1)for(int k=0;k<NMASK;k++)if((b.has>>k&1)&&!(m&k)){int t=m|k;Ser x=smul(a.d[m],b.d[k]);if(r.has>>t&1)sadd(r.d[t],x);else{r.d[t]=std::move(x);r.has|=1u<<t;}}return r;}
static E operator*(const E&a,const S&s){E r;if(exact0(s))return r;r.has=a.has;for(int m=0;m<NMASK;m++)if(a.has>>m&1){r.d[m]=a.d[m];for(auto&x:r.d[m])x=x*s;}return r;}
static E du(const E&a,int shift){E r;r.has=a.has;for(int m=0;m<NMASK;m++)if(a.has>>m&1){r.d[m]=a.d[m];S w=Wt[m]+(m?si(shift):si(0));for(size_t n=0;n<r.d[m].size();n++)r.d[m][n]=r.d[m][n]*(w-si(n)*sS);}return r;}
static Ser serinv(const Ser&a){Ser r(cap);S i0=sinv(a[0]);r[0]=i0;for(int n=1;n<cap;n++){S t;for(int j=1;j<=n&&j<(int)a.size();j++)t=t+a[j]*r[n-j];r[n]=-(t*i0);}return r;}
static E einv(const E&a){Ser b=serinv(a.d[0]);E n=a;n.has&=~1u;E nb=n*ec(b);E t=ec(si(1)),o=t;for(int i=0;i<3;i++){t=-(t*nb);if(!t.has)break;o=o+t;}return o*ec(b);}
static E eexpnil(const E&x){E o=ec(si(1)),t=o;for(int i=1;i<=3;i++){t=t*x*sq(1,i);if(!t.has)break;o=o+t;}return o;}
// 2-jets in (u,zeta,zetabar,z)
static inline int ix(int i,int j){if(i>j)std::swap(i,j);static const int o[4]={0,3,5,6};return o[i]+j;} // 0..9: (0,0..3)=0..3,(1,1..3)=4..6,(2,2..3)=7,8,(3,3)=9
struct J{E v,g[4],h[10];};
static J operator+(const J&a,const J&b){J r;r.v=a.v+b.v;for(int i=0;i<4;i++)r.g[i]=a.g[i]+b.g[i];for(int i=0;i<10;i++)r.h[i]=a.h[i]+b.h[i];return r;}
static J operator*(const J&a,const S&s){J r;r.v=a.v*s;for(int i=0;i<4;i++)r.g[i]=a.g[i]*s;for(int i=0;i<10;i++)r.h[i]=a.h[i]*s;return r;}
static J operator*(const J&a,const J&b){J r;r.v=a.v*b.v;for(int i=0;i<4;i++)r.g[i]=a.g[i]*b.v+a.v*b.g[i];for(int i=0;i<4;i++)for(int j=i;j<4;j++)r.h[ix(i,j)]=a.h[ix(i,j)]*b.v+a.v*b.h[ix(i,j)]+a.g[i]*b.g[j]+a.g[j]*b.g[i];return r;}
static J jc(const S&s){J r;r.v=ec(s);return r;}
static J jser(const Ser&s){J r;r.v=ec(s);E d=du(r.v,0);r.g[0]=d;r.h[0]=du(d,0);return r;}
static J coord(int i,const S&v){J r;r.v=ec(v);r.g[i]=ec(si(1));return r;}
static J jinvnum(const J&a){// inverse of mask-0, order z^0 jet
  E i=einv(a.v);J r;r.v=i;E i2=i*i,i3=i2*i;for(int k=0;k<4;k++)r.g[k]=-(a.g[k]*i2);for(int p=0;p<4;p++)for(int q=p;q<4;q++)r.h[ix(p,q)]=a.g[p]*a.g[q]*i3*si(2)-a.h[ix(p,q)]*i2;return r;}
struct Bg{S h,s,k,q,D;Ser N0,K0,P0,e2k,meas,oneS;
  static Ser powbin(const S&a,int sign){// (1+sign*z)^a
    Ser r(cap);r[0]=si(1);for(int n=1;n<cap;n++)r[n]=r[n-1]*(a-si(n-1))*sq(1,n)*si(sign);return r;}
  static Ser pow2(const S&a){Ser b=powbin(a,-1);Ser r(cap);for(int n=0;2*n<cap;n++)r[2*n]=b[n];return r;}
  void init(){h=sh();s=si(1)+h;sS=s;k=(si(2)+h)/s;q=h-si(1);D=si(3)+h;}
  void series(){N0=pow2(-(h/s));K0=pow2(sinv(s));meas=K0;e2k=smul(powbin(k,-1),powbin(-k,1));
    P0=Ser(cap);for(int n=1;n<cap;n+=2)P0[n]=sq(-1,n);}
}bg;
// ---- unknown layout ----
enum{P_,a_,b1,b2,b3,S11,S12,S13,S22,S23,S33,et,NE,Au=0,A1,A2,A3,NM};
static const int chE[NE]={0,0,1,-1,0,2,0,1,-2,-1,0,0};   // charge carried by the index
static const int chM[NM]={0,1,-1,0};
struct Mon{int f,a,b,c;};
typedef vector<S> Coef;                      // per mass order
struct Fld{int odd;int W,m;vector<Mon> un;vector<Coef> c;}; // solution storage
static vector<Mon> unknowns(int W,int m,int odd){vector<Mon> r;int nf=odd?NM:NE;for(int f=0;f<nf;f++){int ch=m-(odd?chM[f]:chE[f]);
   int par,deg;if(!odd){bool b=(f==b1||f==b2||f==b3);par=(b?W+1:W)&1;deg=b?W+1:W;}else{par=(f==Au?W+1:W)&1;deg=f==Au?W+1:W;}
   for(int c=0;c<=deg;c++)for(int b=0;b<=deg;b++){int a=b+ch;if(a<0||a+b+c>deg||((a+b+c)&1)!=par)continue;r.push_back({f,a,b,c});}}return r;}
static S spow(const S&x,int e){S r=si(1);while(e-->0)r=r*x;return r;}
struct Pt{S t,z;};
struct Monv{S v,g[4],h[10];};
static vector<S> powt,powz;
static Monv monv(const Mon&m){auto T=[&](int e){return e<0?S():powt[e];};auto Z=[&](int e){return e<0?S():powz[e];};
  Monv r;int a=m.a,b=m.b,c=m.c;S zc=Z(c),z1=Z(c-1),z2=Z(c-2);S tt=T(a+b),t1=T(a+b-1),t2=T(a+b-2);
  r.v=tt*zc;r.g[1]=t1*zc*si(a);r.g[2]=t1*zc*si(b);r.g[3]=tt*z1*si(c);
  r.h[ix(1,1)]=t2*zc*si(a*(a-1));r.h[ix(1,2)]=t2*zc*si(a*b);r.h[ix(2,2)]=t2*zc*si(b*(b-1));r.h[ix(1,3)]=t1*z1*si(a*c);r.h[ix(2,3)]=t1*z1*si(b*c);r.h[ix(3,3)]=tt*z2*si(c*(c-1));return r;}
struct FJ{J f[NE];bool on=false;};  // field jets
static void addterm(FJ&F,int mask,const Mon&m,const Coef&c,const Monv&w){
  Ser s(c.begin(),c.begin()+std::min((int)c.size(),cap));bool nz=false;for(auto&x:s)if(!exact0(x))nz=true;if(!nz)return;
  J&j=F.f[m.f];auto put=[&](E&e,const S&k){if(exact0(k))return;Ser x=s;for(auto&y:x)y=y*k;if(e.has>>mask&1)sadd(e.d[mask],x);else{e.d[mask]=x;e.has|=1u<<mask;}};
  put(j.v,w.v);for(int i=1;i<4;i++)put(j.g[i],w.g[i]);for(int i=4;i<10;i++)put(j.h[i],w.h[i]);F.on=true;}
static void finish(FJ&F,int nf,int shift){for(int f=0;f<nf;f++){J&j=F.f[f];E d=du(j.v,shift);j.g[0]=d;j.h[0]=du(d,shift);for(int i=1;i<4;i++)j.h[ix(0,i)]=du(j.g[i],shift);}}
static const int SI[3][3]={{S11,S12,S13},{S12,S22,S23},{S13,S23,S33}};
struct Res{E X[4][4],Xf,XP,XA[4];bool mag;E gi[4][4];};
struct Geo{S w2,t,z;S Oi[3][3],O[3][3];S Y[3];};
static Geo geo(const Pt&p){Geo g;g.t=p.t;g.z=p.z;g.w2=si(1)-p.t*p.t-p.z*p.z;S y[3]={p.t,p.t,p.z};g.Y[0]=p.t*sq(1,2);g.Y[1]=p.t*sq(1,2);g.Y[2]=p.z;
  S fl[3][3],fi[3][3];fl[0][1]=fl[1][0]=sq(1,2);fl[2][2]=si(1);fi[0][1]=fi[1][0]=si(2);fi[2][2]=si(1);S iw=sinv(g.w2);
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){g.O[i][j]=fl[i][j]+g.Y[i]*g.Y[j]*iw;g.Oi[i][j]=fi[i][j]-y[i]*y[j];}return g;}
static Res equations(const Pt&p,const FJ&Fe,const FJ&Fm){
  Res R;J zc=coord(1,p.t),zb=coord(2,p.t),zz=coord(3,p.z);J one=jc(si(1));
  J w2=one+zc*zb*si(-1)+zz*zz*si(-1);J iw=jinvnum(w2);J Y[3]={zb*sq(1,2),zc*sq(1,2),zz};
  J e2u;e2u.v=ec(si(1));e2u.g[0]=ec(si(2));e2u.h[0]=ec(si(4));
  J N=jser(bg.N0)*e2u,K=jser(bg.K0)*e2u;J G[4][4];
  G[0][0]=N*(one+Fe.f[a_]);for(int A=0;A<3;A++)G[0][A+1]=G[A+1][0]=Fe.f[b1+A]*e2u;
  J eY=one+Fe.f[et];
  for(int A=0;A<3;A++)for(int B=A;B<3;B++){J x=Y[A]*Y[B]*iw*eY+Fe.f[SI[A][B]];if(A+B==1)x=x+jc(sq(1,2));if(A==2&&B==2)x=x+one;G[A+1][B+1]=G[B+1][A+1]=K*x;}
  J r=K*w2*eY; // fibre radius squared
  // inverse metric: body block then nilpotent series
  Geo g=geo(p);E B0[4][4],Nn[4][4];B0[0][0]=ec(serinv(bg.N0));E iK=ec(serinv(bg.K0));for(int A=0;A<3;A++)for(int B=0;B<3;B++)B0[A+1][B+1]=iK*g.Oi[A][B];
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){Nn[i][j]=G[i][j].v;Nn[i][j].has&=~1u;}
  auto mm=[&](E a[4][4],E b[4][4],E o[4][4]){for(int i=0;i<4;i++)for(int j=0;j<4;j++){E s;for(int k=0;k<4;k++)if(a[i][k].has&&b[k][j].has)s=s+a[i][k]*b[k][j];o[i][j]=s;}};
  E BN[4][4],T[4][4],U[4][4];mm(B0,Nn,BN);for(int i=0;i<4;i++)for(int j=0;j<4;j++){R.gi[i][j]=B0[i][j];T[i][j]=B0[i][j];}
  for(int it=0;it<3;it++){mm(BN,T,U);bool any=false;for(int i=0;i<4;i++)for(int j=0;j<4;j++){T[i][j]=-U[i][j];if(T[i][j].has)any=true;R.gi[i][j]=R.gi[i][j]+T[i][j];}if(!any)break;}
  E (&gi)[4][4]=R.gi;
  static thread_local E Gl[4][4][4],Gu[4][4][4];
  for(int c=0;c<4;c++)for(int a=0;a<4;a++)for(int b=a;b<4;b++)Gl[c][a][b]=Gl[c][b][a]=(G[c][b].g[a]+G[c][a].g[b]-G[a][b].g[c])*sq(1,2);
  for(int c=0;c<4;c++)for(int a=0;a<4;a++)for(int b=a;b<4;b++){E s;for(int e=0;e<4;e++)if(gi[c][e].has&&Gl[e][a][b].has)s=s+gi[c][e]*Gl[e][a][b];Gu[c][a][b]=Gu[c][b][a]=s;}
  auto dd=[&](int c,int d,int a,int b)->const E&{return G[a][b].h[ix(c,d)];};
  int pr[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};E RM[6][6];
  for(int i=0;i<6;i++)for(int j=i;j<6;j++){int a=pr[i][0],b=pr[i][1],c=pr[j][0],d=pr[j][1];E x=(dd(b,c,a,d)+dd(a,d,b,c)-dd(a,c,b,d)-dd(b,d,a,c))*sq(1,2);
     for(int e=0;e<4;e++)x=x+Gl[e][b][c]*Gu[e][a][d]-Gl[e][b][d]*Gu[e][a][c];RM[i][j]=RM[j][i]=x;}
  auto pi=[&](int a,int b){for(int i=0;i<6;i++)if(pr[i][0]==a&&pr[i][1]==b)return i;return -1;};
  E ir=einv(r.v);E ps1[4],ps2[10];for(int i=0;i<4;i++)ps1[i]=r.g[i]*ir*sq(1,2);for(int i=0;i<4;i++)for(int j=i;j<4;j++)ps2[ix(i,j)]=r.h[ix(i,j)]*ir*sq(1,2)-ps1[i]*ps1[j]*si(2);
  J P=Fe.f[P_];J p0=jser(bg.P0);E P1[4],P2[10];for(int i=0;i<4;i++)P1[i]=P.g[i]+p0.g[i];for(int i=0;i<10;i++)P2[i]=P.h[i]+p0.h[i];
  E e2k=eexpnil(P.v*(bg.k*si(2)))*ec(bg.e2k);
  R.mag=Fm.on;E Fd[4][4],Fup[4][4],FF[4][4],F2;
  if(R.mag){for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a!=b)Fd[a][b]=Fm.f[b].g[a]-Fm.f[a].g[b];
    for(int a=0;a<4;a++)for(int c=0;c<4;c++){E s;for(int e=0;e<4;e++)s=s+gi[c][e]*Fd[a][e];Fup[a][c]=s;} // F_a^c
    for(int a=0;a<4;a++)for(int b=a;b<4;b++){E s;for(int c=0;c<4;c++)s=s+Fup[a][c]*Fd[b][c];FF[a][b]=FF[b][a]=s;}
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)F2=F2+gi[a][b]*FF[a][b];}
  auto hess=[&](E*f1,E*f2,int a,int b){E x=f2[ix(a,b)];for(int c=0;c<4;c++)x=x-Gu[c][a][b]*f1[c];return x;};
  E Hp[4][4],HP[4][4];S q=bg.q,k=bg.k,s=bg.s;
  for(int b=0;b<4;b++)for(int d=b;d<4;d++){E x;for(int a=0;a<4;a++)for(int c=0;c<4;c++){if(a==b||c==d||!gi[a][c].has)continue;int sg=1,aa=a,bb=b,cc=c,d1=d;if(aa>bb){std::swap(aa,bb);sg=-sg;}if(cc>d1){std::swap(cc,d1);sg=-sg;}
        E y=gi[a][c]*RM[pi(aa,bb)][pi(cc,d1)];x=sg>0?x+y:x-y;}
     Hp[b][d]=Hp[d][b]=hess(ps1,ps2,b,d);HP[b][d]=HP[d][b]=hess(P1,P2,b,d);
     x=x-(Hp[b][d]+ps1[b]*ps1[d])*q-P1[b]*P1[d]*k;
     if(R.mag)x=x+e2k*(FF[b][d]-G[b][d].v*F2*sinv(s*si(2)))*sq(1,2);
     R.X[b][d]=R.X[d][b]=x;}
  E psu[4],Pu[4];for(int a=0;a<4;a++)for(int b=0;b<4;b++){psu[a]=psu[a]+gi[a][b]*ps1[b];Pu[a]=Pu[a]+gi[a][b]*P1[b];}
  E bp,bP,pp,pP;for(int a=0;a<4;a++){for(int b=0;b<4;b++){bp=bp+gi[a][b]*Hp[a][b];bP=bP+gi[a][b]*HP[a][b];}pp=pp+psu[a]*ps1[a];pP=pP+psu[a]*P1[a];}
  R.Xf=ir*(q-si(1))-bp-pp*q;R.XP=bP+pP*q;
  if(R.mag){R.Xf=R.Xf-e2k*F2*sinv(s*si(4));R.XP=R.XP+e2k*F2*sq(1,4);
    for(int b=0;b<4;b++){E x;for(int a=0;a<4;a++){for(int c=0;c<4;c++){E y=Fm.f[b].h[ix(c,a)]-Fm.f[a].h[ix(c,b)]; // d_c F_ab
          for(int e=0;e<4;e++)y=y-Gu[e][c][a]*Fd[e][b]-Gu[e][c][b]*Fd[a][e];x=x+gi[a][c]*y;}
          x=x+(Pu[a]*(k*si(2))+psu[a]*q)*Fd[a][b];}R.XA[b]=x;}}
  return R;}
// ---- moments on S^{2+h} ----
static S mom(int a,int b,int c){if(a!=b||(c&1))return S();S r=si(1);for(int i=1;i<=a;i++)r=r*si(i);for(int i=0;i<c/2;i++)r=r*sq(2*i+1,2);S d=si(1);for(int i=0;i<a+c/2;i++)d=d*((si(3)+bg.h)*sq(1,2)+si(i));return r*sinv(d);}
static vector<Pt> pts;
static int GAUGE=0;
typedef vector<vector<S>> Mat;
static void gaugerows(const vector<Mon>&un,int m,int odd,Mat&M,vector<int>&divrow){
  int n=un.size();S q=bg.q;S y0;
  for(auto&p:pts){Geo g=geo(p);S y[3]={p.t,p.t,p.z};powt.clear();powz.clear();S a=si(1),b=si(1);for(int i=0;i<30;i++){powt.push_back(a);powz.push_back(b);a=a*p.t;b=b*p.z;}
    vector<S> r1(n);Mat rT(3,vector<S>(n));S dm=si(2)+bg.h;
    for(int i=0;i<n;i++){auto&u=un[i];Monv w=monv(u);
      int A=odd?u.f-A1:u.f-b1;bool vec=odd?u.f>=A1:(u.f>=b1&&u.f<=b3);
      if(vec){S x;for(int B=0;B<3;B++)x=x+g.Oi[A][B]*w.g[B+1];r1[i]=x-dm*y[A]*w.v;}
      if(!odd&&u.f>=S11){// S'_{BC} and its derivatives for this unit field
        S T[3][3],dT[3][3][3],e,de[3];S iw=sinv(g.w2);S dw[3]={-p.t,-p.t,si(-2)*p.z};S fl[3][3];fl[0][1]=fl[1][0]=sq(1,2);fl[2][2]=si(1);
        if(u.f==et){e=w.v;for(int C=0;C<3;C++)de[C]=w.g[C+1];
          for(int B=0;B<3;B++)for(int C=0;C<3;C++){T[B][C]=w.v*g.Y[B]*g.Y[C]*iw;for(int F=0;F<3;F++)dT[F][B][C]=w.g[F+1]*g.Y[B]*g.Y[C]*iw+w.v*(fl[F][B]*g.Y[C]+g.Y[B]*fl[F][C])*iw-w.v*g.Y[B]*g.Y[C]*iw*iw*dw[F];}}
        else for(int B=0;B<3;B++)for(int C=0;C<3;C++)if(SI[B][C]==u.f){T[B][C]=w.v;for(int F=0;F<3;F++)dT[F][B][C]=w.g[F+1];}
        // trace derivative: tr = Oi^{AB}T_AB + q e ; dOi^{AB}/dy^F = -(delta^A_F y^B + y^A delta^B_F)
        for(int C=0;C<3;C++){S x;for(int A1_=0;A1_<3;A1_++)for(int B=0;B<3;B++)x=x+g.Oi[A1_][B]*dT[A1_][B][C];
          for(int F=0;F<3;F++)x=x-(si(4)+q)*y[F]*T[F][C];x=x+q*e*g.Y[C]*iw;
          S dt=q*de[C];for(int A1_=0;A1_<3;A1_++)for(int B=0;B<3;B++)dt=dt+g.Oi[A1_][B]*dT[C][A1_][B];for(int B=0;B<3;B++)dt=dt-si(2)*y[B]*T[C][B];
          rT[C][i]=x-dt*sinv(dm);}}}
    divrow.push_back(M.size());M.push_back(r1);if(!odd)for(auto&r:rT)M.push_back(r);}
  // low moments
  auto mm=[&](int a,int b,int c){return (a<0||b<0||c<0)?S():mom(a,b,c);};
  if(odd){if(m==0){vector<S> r(n);for(int i=0;i<n;i++)if(un[i].f==Au)r[i]=mm(un[i].a,un[i].b,un[i].c);M.push_back(r);}}
  else{// c moment with harmonic Hh = monomial (da,db,dc)
    auto cm=[&](int da,int db,int dc){vector<S> r(n);for(int i=0;i<n;i++){auto&u=un[i];int a=u.a+da,b=u.b+db,c=u.c+dc;
        // tr = (delta^{AB}-y^A y^B)S_AB + eta (y^2+h-1); delta^{12}=2, y=(zeta,zetab,z), y^2=zeta zetab+z^2
        if(u.f==S11)r[i]=-mm(a+2,b,c);if(u.f==S22)r[i]=-mm(a,b+2,c);if(u.f==S33)r[i]=mm(a,b,c)-mm(a,b,c+2);
        if(u.f==S12)r[i]=si(4)*mm(a,b,c)-si(2)*mm(a+1,b+1,c);if(u.f==S13)r[i]=-si(2)*mm(a+1,b,c+1);if(u.f==S23)r[i]=-si(2)*mm(a,b+1,c+1);
        if(u.f==et)r[i]=mm(a+1,b+1,c)+mm(a,b,c+2)+q*mm(a,b,c);}M.push_back(r);};
    if(m==0){cm(0,0,0);cm(0,0,1);}if(m==1)cm(0,1,0);if(m==-1)cm(1,0,0);
    vector<S> r(n);for(int i=0;i<n;i++){auto&u=un[i];
      if(m==0){if(u.f==b1)r[i]=mm(u.a+1,u.b,u.c);if(u.f==b2)r[i]=-mm(u.a,u.b+1,u.c);}
      if(m==-1){if(u.f==b3)r[i]=mm(u.a+1,u.b,u.c);if(u.f==b2)r[i]=-si(2)*mm(u.a,u.b,u.c+1);}
      if(m==1){if(u.f==b3)r[i]=mm(u.a,u.b+1,u.c);if(u.f==b1)r[i]=-si(2)*mm(u.a,u.b,u.c+1);}}
    if(abs(m)<=1)M.push_back(r);}}
struct Sol{vector<S> x;vector<int> fr,piv;Mat R;};
static Sol lsolve(const Mat&M,const vector<S>&b){int n=M[0].size(),m=M.size();Mat R(m);for(int i=0;i<m;i++){R[i]=M[i];R[i].push_back(b[i]);}
  Sol s;int row=0;for(int j=0;j<n;j++){int p=-1,bv=INF;for(int i=row;i<m;i++)if(!isz(R[i][j])&&val(R[i][j])<bv){bv=val(R[i][j]);p=i;}
    if(p<0){for(int i=row;i<m;i++)CHECK(prec(R[i][j])>=3,"free column at low precision %d",prec(R[i][j]));s.fr.push_back(j);continue;}
    std::swap(R[p],R[row]);S iv=sinv(R[row][j]);for(int k=j+1;k<=n;k++)R[row][k]=R[row][k]*iv;R[row][j]=si(1);
    for(int k=0;k<j;k++)if(std::find(s.fr.begin(),s.fr.end(),k)==s.fr.end())R[row][k]=S();
    for(int i=0;i<m;i++){if(i==row||exact0(R[i][j]))continue;S f=R[i][j];R[i][j]=S();if(isz(f)&&val(f)>50)continue;for(int k=j+1;k<=n;k++)if(!exact0(R[row][k]))R[i][k]=R[i][k]-f*R[row][k];}
    row++;s.piv.push_back(j);}
  s.x.assign(n,S());for(int i=0;i<row;i++)s.x[s.piv[i]]=R[i][n];
  for(int i=0;i<m;i++){S e=-b[i];for(int j=0;j<n;j++)if(!exact0(s.x[j])&&!exact0(M[i][j]))e=e+M[i][j]*s.x[j];CHECK(isz(e)&&prec(e)>=2,"inconsistent equation row %d val %d prec %d",i,val(e),prec(e));}
  R.resize(row);s.R=R;return s;}
struct Leg{char t;int l,m;char ext;};
static vector<Leg> legs;
static const int NEQ_E=12,NEQ_M=4;
static void eqvec(const Res&R,int mask,int odd,int n,vector<S>&o){auto get=[&](const E&e){return (e.has>>mask&1)&&(int)e.d[mask].size()>n?e.d[mask][n]:S();};
  if(odd){for(int b=0;b<4;b++)o.push_back(get(R.XA[b]));}else{for(int a=0;a<4;a++)for(int b=a;b<4;b++)o.push_back(get(R.X[a][b]));o.push_back(get(R.Xf));o.push_back(get(R.XP));}}
static void setpow(const Pt&p){powt.clear();powz.clear();S a=si(1),b=si(1);for(int i=0;i<30;i++){powt.push_back(a);powz.push_back(b);a=a*p.t;b=b*p.z;}}
static Mat linop(const vector<Mon>&un,int m,int odd,const S&j){// flat linear operator at exponent j, by one-mask evaluation
  int sc=cap,sn=NMASK;S w1=Wt[1];cap=1;NMASK=2;bg.series();Wt[1]=j;int n=un.size();Mat M(pts.size()*(odd?NEQ_M:NEQ_E),vector<S>(n));
  for(size_t ip=0;ip<pts.size();ip++){setpow(pts[ip]);for(int i=0;i<n;i++){FJ Fe,Fm;Coef one(1,si(1));addterm(odd?Fm:Fe,1,un[i],one,monv(un[i]));finish(Fe,NE,0);finish(Fm,NM,1);
      Res R=equations(pts[ip],Fe,Fm);vector<S> o;eqvec(R,1,odd,0,o);for(size_t e=0;e<o.size();e++)M[ip*(odd?NEQ_M:NEQ_E)+e][i]=o[e];}}
  cap=sc;NMASK=sn;Wt[1]=w1;bg.series();return M;}
static Fld solveOrders(int W,int m,int odd,int target,map<int,Fld>&sub,int nmax,const Fld*init){
  Fld F;F.W=W;F.m=m;F.odd=odd;if(init)F=*init;else{F.un=unknowns(W,m,odd);F.c.assign(F.un.size(),Coef());}
  // Use a smaller grid during elimination. contract checks the resulting
  // lower equations on the full overdetermined moment grid.
  auto full=pts; int size=(W/2+2)*(W/2+3)/2+1;
  if(pts.size()>size) pts.resize(size);
  int n0=init?1:0;
  for(int n=n0;n<=nmax;n++){cap=n+1;bg.series();S j=si(W)-si(n)*bg.s;Mat M=linop(F.un,m,odd,j);vector<S> rhs;
    for(auto&p:pts){setpow(p);FJ Fe,Fm;for(auto&kv:sub)for(size_t i=0;i<kv.second.un.size();i++)addterm(kv.second.odd?Fm:Fe,kv.first,kv.second.un[i],kv.second.c[i],monv(kv.second.un[i]));
      for(size_t i=0;i<F.un.size();i++)addterm(odd?Fm:Fe,target,F.un[i],F.c[i],monv(F.un[i]));
      finish(Fe,NE,0);finish(Fm,NM,1);Res R=equations(p,Fe,Fm);vector<S> o;eqvec(R,target,odd,n,o);for(auto&x:o)rhs.push_back(-x);
      vector<S> bod;eqvec(R,0,0,n,bod);for(auto&x:bod)CHECK(isz(x),"background");}
    vector<int> dr;size_t base=M.size();gaugerows(F.un,m,odd,M,dr);rhs.resize(M.size());
    if(GAUGE&&!odd&&!init&&(n==1||n==3||n==5)){// alternative radial gauge: div b = G * z(1-z^2)^2 * l=2-ish harmonic
      S co=si(GAUGE*(n==3?-2:1));for(size_t ip=0;ip<pts.size();ip++){S yv=m==0?pts[ip].t*pts[ip].t-si(2)*pts[ip].z*pts[ip].z:spow(pts[ip].t,abs(m))*(abs(m)==1?pts[ip].z:si(1));
        if(((W&1)==((abs(m)==0?0:(abs(m)==1?0:m))&1)))rhs[dr[ip]]=co*yv;}}
    Sol s=lsolve(M,rhs);CHECK(s.fr.empty()||n==0,"free at n=%d",n);
    for(size_t i=0;i<F.un.size();i++){F.c[i].resize(n);F.c[i].push_back(s.x[i]);}
    if(getenv("VERB"))fprintf(stderr,"  mask %d order %d unknowns %zu free %zu\n",target,n,F.un.size(),s.fr.size());}
  pts=full; return F;}
// null vectors of flat operator (exponent j) with extra zero constraints
static vector<vector<S>> nullsp(const vector<Mon>&un,int m,int odd,const S&j,std::function<bool(const Mon&)> kill){Mat M=linop(un,m,odd,j);vector<int> dr;gaugerows(un,m,odd,M,dr);
  int n=un.size();for(int i=0;i<n;i++)if(kill(un[i])){vector<S> r(n);r[i]=si(1);M.push_back(r);}
  Sol s=lsolve(M,vector<S>(M.size()));vector<vector<S>> o;for(int f:s.fr){vector<S> v(n);v[f]=si(1);for(size_t i=0;i<s.piv.size();i++)v[s.piv[i]]=-s.R[i][f];
     for(auto&r:M){S e;for(int k=0;k<n;k++)e=e+r[k]*v[k];CHECK(isz(e),"null vector");}o.push_back(v);}return o;}
static map<std::array<int,3>,S> harm3(int l,int m){// 3D solid harmonic (independent of w) of charge m: sum c_b zeta^{b+m}.. z^{l-..}
  map<std::array<int,3>,S> r;int am=abs(m);S c=si(1);for(int b=0;am+2*b<=l;b++){int z=l-am-2*b;int A=b+(m>0?m:0),B=b+(m<0?-m:0);r[{A,B,z}]=c;
    // Laplacian: 4 d dbar + dz^2 : 4 A' B' c' + z(z-1)c =0
    c=-(c*si(z*(z-1)))*sinv(si(4*(b+1)*(am+b+1)));}return r;}
static Fld external(const Leg&L){Fld F;F.W=L.l;F.m=L.m;F.odd=L.t=='B';F.un=unknowns(L.l,L.m,F.odd);F.c.assign(F.un.size(),Coef(1));
  auto set=[&](int f,int a,int b,int c,const S&v){for(size_t i=0;i<F.un.size();i++)if(F.un[i].f==f&&F.un[i].a==a&&F.un[i].b==b&&F.un[i].c==c){F.c[i][0]=F.c[i][0]+v;return;}CHECK(false,"missing monomial");};
  int am=abs(L.m);
  if(L.ext=='N'){auto H=harm3(L.l,L.m);
    if(L.t=='E'){S nrm;if((L.l-am)%2==0){// coefficient of top D-power at z^2=1-zeta zetabar
        for(auto&kv:H){int c=kv.first[2];nrm=nrm+kv.second*si((c/2)%2?-1:1);}}else for(auto&kv:H){int c=kv.first[2];nrm=nrm+kv.second*si(((c-1)/2)%2?-1:1);}
      S in=sinv(nrm);for(auto&kv:H)set(P_,kv.first[0],kv.first[1],kv.first[2],kv.second*in);}
    else{vector<std::pair<Mon,S>> T;auto ad=[&](int f,int a,int b,int c,const S&v){if(!exact0(v)&&!isz(v))T.push_back({{f,a,b,c},v});};
      for(auto&kv:H){int a=kv.first[0],b=kv.first[1],c=kv.first[2];S v=kv.second;
        if(c)ad(A1,a,b+1,c-1,v*sq(c,2));if(a)ad(A1,a-1,b,c+1,-(v*si(a)));if(b)ad(A2,a,b-1,c+1,v*si(b));if(c)ad(A2,a+1,b,c-1,-(v*sq(c,2)));ad(A3,a,b,c,v*si(a-b));}
      // normalisation: reduce z dz -> -(zeta dzetabar+zetabar dzeta)/2 , z^2 -> 1- zeta zetabar, lowest coefficient of the index with m
      S nrm;bool odd3=(L.l+am)&1; if(odd3){for(auto&t:T){auto&u=t.first;// need coefficient of zeta^{m-1}dzeta (m>0), zetabar^{|m|-1}dzetabar (m<0), zetabar dzeta (m=0)
            int f=u.f,a=u.a,b=u.b,c=u.c;S v=t.second;auto red=[&](int ff,int a_,int b_,int c_,S v_){CHECK(c_%2==0,"parity");int ta,tb,tf;if(L.m>0){tf=A1;ta=L.m-1;tb=0;}else if(L.m<0){tf=A2;ta=0;tb=-L.m-1;}else{tf=A1;ta=0;tb=1;}
               if(ff!=tf)return;int k=ta-a_;if(k<0||tb-b_!=k||k>c_/2)return;S w=v_;for(int i=0;i<k;i++)w=w*sq(-(c_/2-i),i+1);nrm=nrm+w;};
            if(f==A3){red(A1,a,b+1,c-1,-(v*sq(1,2)));red(A2,a+1,b,c-1,-(v*sq(1,2)));}else red(f,a,b,c,v);}}else nrm=si(1);
      S in=sinv(nrm);for(auto&t:T)set(t.first.f,t.first.a,t.first.b,t.first.c,t.second*in);}}
  else{// SO(h+1) continuation: no z-dependence in the reduced representation
    CHECK(((L.l+am)&1)==(L.t=='B'),"leg not available in SO(h+1) ansatz");
    if(L.t=='E'){auto v=nullsp(F.un,L.m,0,si(L.l),[&](const Mon&u){return u.f!=P_||u.c!=0;});CHECK(v.size()==1,"E null %zu",v.size());int top=(L.l-am)/2;S nr;for(size_t i=0;i<F.un.size();i++)if(F.un[i].f==P_&&F.un[i].c==0&&F.un[i].a==top+(L.m>0?L.m:0))nr=v[0][i];S in=sinv(nr);for(size_t i=0;i<F.un.size();i++)F.c[i][0]=v[0][i]*in;}
    else{auto v=nullsp(F.un,L.m,1,si(L.l),[&](const Mon&u){return u.f==Au||u.f==A3||u.c!=0;});CHECK(v.size()==1,"B null %zu",v.size());S nr;for(size_t i=0;i<F.un.size();i++){auto&u=F.un[i];if(u.c)continue;
        if(L.m>0&&u.f==A1&&u.a==L.m-1&&u.b==0)nr=v[0][i];if(L.m<0&&u.f==A2&&u.a==0&&u.b==-L.m-1)nr=v[0][i];if(L.m==0&&u.f==A1&&u.a==0&&u.b==1)nr=v[0][i];}S in=sinv(nr);for(size_t i=0;i<F.un.size();i++)F.c[i][0]=v[0][i]*in;}}
  // verify that the tide solves the flat equations with j=l in the chosen gauge
  Mat M=linop(F.un,L.m,F.odd,si(L.l));vector<int> dr;gaugerows(F.un,L.m,F.odd,M,dr);for(auto&r:M){S e;for(size_t k=0;k<r.size();k++)e=e+r[k]*F.c[k][0];CHECK(isz(e),"external tide fails flat equation");}
  return F;}
// contraction of target residual with dressed test leg; returns I_n
static vector<S> contract(map<int,Fld>&sub,int target,const Fld&T,int WT,int nmax,int Wtot){
  cap=nmax+1;bg.series();int dm=Wtot+4;vector<std::array<int,2>> mons;for(int c=0;c<=dm;c+=2)for(int a=0;2*a+c<=dm;a++)mons.push_back({a,c});
  Mat V;Mat rh;
  for(auto&p:pts){setpow(p);Geo g=geo(p);FJ Fe,Fm,Te,Tm;for(auto&kv:sub)for(size_t i=0;i<kv.second.un.size();i++)addterm(kv.second.odd?Fm:Fe,kv.first,kv.second.un[i],kv.second.c[i],monv(kv.second.un[i]));finish(Fe,NE,0);finish(Fm,NM,1);
    Res R=equations(p,Fe,Fm);
    for(size_t i=0;i<T.un.size();i++)addterm(T.odd?Tm:Te,1,T.un[i],T.c[i],monv(T.un[i]));
    auto tv=[&](const FJ&f,int c){const E&e=f.f[c].v;return (e.has>>1&1)?e.d[1]:Ser(1);};auto X=[&](const E&e){return (e.has>>target&1)?e.d[target]:Ser(1);};
    for(int mk=0;mk<target;mk++){if((mk&target)!=mk)continue;for(int a=0;a<4;a++){for(int b=a;b<4;b++)if(R.X[a][b].has>>mk&1)for(auto&x:R.X[a][b].d[mk])CHECK(isz(x),"lower mask %d residual X",mk);if(R.mag&&(R.XA[a].has>>mk&1))for(auto&x:R.XA[a].d[mk])CHECK(isz(x),"lower mask residual A");}if(R.XP.has>>mk&1)for(auto&x:R.XP.d[mk])CHECK(isz(x),"lower mask residual P");}
    Ser iN=serinv(bg.N0),iK=serinv(bg.K0),I(cap);
    if(!T.odd){Ser hAB[3][3];for(int A=0;A<3;A++)for(int B=0;B<3;B++){hAB[A][B]=tv(Te,SI[A][B]);Ser e=tv(Te,et);S c=g.Y[A]*g.Y[B]*sinv(g.w2);for(auto&x:e)x=x*c;sadd(hAB[A][B],e);}
      Ser a4=tv(Te,a_),e4=tv(Te,et);Ser tr=smul(X(R.X[0][0]),iN);Ser hX=smul(smul(X(R.X[0][0]),a4),iN);Ser h4=a4;
      Ser Xf=X(R.Xf);{Ser y=Xf;for(auto&x:y)x=x*bg.q;sadd(tr,y);y=smul(y,e4);sadd(hX,y);y=e4;for(auto&x:y)x=x*bg.q;sadd(h4,y);}
      for(int A=0;A<3;A++)for(int B=0;B<3;B++){Ser y=smul(X(R.X[A+1][B+1]),iK);for(auto&x:y)x=x*g.Oi[A][B];sadd(tr,y);y=hAB[A][B];for(auto&x:y)x=x*g.Oi[A][B];sadd(h4,y);
        Ser up(1);for(int C=0;C<3;C++)for(int D=0;D<3;D++){Ser v=hAB[C][D];S c=g.Oi[A][C]*g.Oi[B][D];for(auto&x:v)x=x*c;sadd(up,v);}sadd(hX,smul(smul(X(R.X[A+1][B+1]),iK),up));}
      for(int A=0;A<3;A++)for(int B=0;B<3;B++){Ser v=smul(smul(X(R.X[0][A+1]),tv(Te,b1+B)),smul(iN,iK));S c=si(2)*g.Oi[A][B];for(auto&x:v)x=x*c;sadd(hX,v);}
      Ser y=smul(tr,h4);for(auto&x:y)x=x*sq(1,2);sadd(I,hX,true);sadd(I,y);y=smul(X(R.XP),tv(Te,P_));for(auto&x:y)x=x*bg.k*si(2);sadd(I,y);}
    else{Ser y=smul(smul(X(R.XA[0]),tv(Tm,Au)),iN);for(int A=0;A<3;A++)for(int B=0;B<3;B++){Ser v=smul(smul(X(R.XA[A+1]),tv(Tm,A1+B)),iK);for(auto&x:v)x=x*g.Oi[A][B];sadd(y,v);}sadd(I,smul(y,bg.e2k),true);}
    I=smul(I,bg.meas);I.resize(cap);
    vector<S> r;for(auto&mn:mons)r.push_back(spow(p.t,2*mn[0])*spow(p.z,mn[1]));V.push_back(r);rh.push_back(I);}
  vector<S> o;for(int n=0;n<cap;n++){vector<S> b;for(auto&r:rh)b.push_back(r[n]);Sol s=lsolve(V,b);CHECK(s.fr.empty(),"average");S a;for(size_t i=0;i<mons.size();i++)a=a+s.x[i]*mom(mons[i][0],mons[i][0],mons[i][1]);o.push_back(a);}return o;}
int main(int c,char**v){ // solver legs prime [h0]
  setprime(strtoull(v[2],0,10));
#ifdef EVALMODE
  H0=fint((i64)strtoull(v[3],0,10));
#endif
  if(getenv("GAUGE"))GAUGE=atoi(getenv("GAUGE"));
  {char*p=v[1];while(*p){Leg L;L.t=*p++;L.l=*p++-'0';L.m=strtol(p,&p,10);L.ext=*p++;legs.push_back(L);if(*p==',')p++;}}
  CHECK(legs.size()==4,"legs");bg.init();int W=0;for(auto&l:legs)W+=l.l;int N=W+1,nmax=N+5;if(getenv("NMAX"))nmax=atoi(getenv("NMAX"));
  int np=0;{int dm=W+4;for(int cc=0;cc<=dm;cc+=2)for(int a=0;2*a+cc<=dm;a++)np++;}np+=3;for(int j=0;pts.size()<np;j++)for(int a=0;a<=j&&pts.size()<np;a++){
    int b=j-a; pts.push_back({si(1+a),si((j%2?-1:1)*(1+b))});}
  auto t0=time(0);
  Wt[0]=si(0);Fld ext[4];for(int i=0;i<4;i++){cap=1;NMASK=2;bg.series();Fld e=external(legs[i]);Wt[1]=si(legs[i].l);map<int,Fld> none;ext[i]=solveOrders(legs[i].l,legs[i].m,legs[i].t=='B',1,none,nmax,&e);}
  fprintf(stderr,"legs done %lds\n",(long)(time(0)-t0));
  int pr[3][3]={{0,1,2},{0,2,1},{1,2,0}};Fld pair[3];
  for(int i=0;i<3;i++){int a=pr[i][0],b=pr[i][1];NMASK=4;Wt[1]=si(legs[a].l);Wt[2]=si(legs[b].l);Wt[3]=si(legs[a].l+legs[b].l);map<int,Fld> sub;sub[1]=ext[a];sub[2]=ext[b];
    pair[i]=solveOrders(legs[a].l+legs[b].l,legs[a].m+legs[b].m,(legs[a].t=='B')^(legs[b].t=='B'),3,sub,nmax,nullptr);fprintf(stderr,"pair %d done %lds\n",i,(long)(time(0)-t0));}
  NMASK=8;for(int m=1;m<8;m++){int w=0;for(int i=0;i<3;i++)if(m>>i&1)w+=legs[i].l;Wt[m]=si(w);}
  map<int,Fld> sub;for(int i=0;i<3;i++)sub[1<<i]=ext[i];sub[3]=pair[0];sub[5]=pair[1];sub[6]=pair[2];
  vector<S> raw=contract(sub,7,ext[3],legs[3].l,nmax,W);
  printf("{\"legs\":\"%s\",\"W\":%d,\"nmax\":%d,\"raw\":[",v[1],W,nmax);for(int n=0;n<=nmax;n++)printf("%s%s",n?",":"",out(raw[n]).c_str());printf("]");
#ifndef EVALMODE
  // tensor (and any other) 1/h poles
  printf(",\"tt\":[");bool first=true;int npole=0;
  for(int i=0;i<3;i++){Fld&F=pair[i];int W12=F.W;vector<std::pair<int,std::pair<S,Fld>>> done;
    for(int n=0;n<=nmax;n++){// residual pole after removing descendants
      vector<S> u;bool any=false;int worst=0;for(size_t k=0;k<F.un.size();k++){S x=F.c[k][n];for(auto&d:done){int nn=n-d.first;if(nn<0)continue;for(size_t r=0;r<d.second.second.un.size();r++){auto&q=d.second.second.un[r];auto&w=F.un[k];if(q.f==w.f&&q.a==w.a&&q.b==w.b&&q.c==w.c)x=x-d.second.first*sinv(bg.h)*d.second.second.c[r][nn];}}
        u.push_back(x);if(val(x)<0&&!isz(x)){any=true;worst=std::min(worst,val(x));}}
      if(!any)continue;npole++;CHECK(worst==-1,"pole order %d pair %d n %d",worst,i,n);int J=W12-n;CHECK(J>=1,"pole in unexpected place pair %d n %d odd %d J %d",i,n,F.odd,J);
      cap=1;NMASK=2;bg.series();auto un=unknowns(J,F.m,F.odd);auto ns=nullsp(un,F.m,F.odd,si(J),[&](const Mon&w){return false;});
      int na=ns.size();auto lead=[&](const S&x,int e){S r;if(isz(x)||val(x)>e)return r;CHECK(val(x)==e,"lead");r=si(1);r.c[0]=x.c[0];return r;};
      auto rescale=[&](vector<S>&v){int mv=INF;for(auto&x:v)if(!isz(x))mv=std::min(mv,val(x));for(auto&x:v)if(x.v!=INF)x.v-=mv;};
      for(auto&v:ns)rescale(v);
      // saturate: make the h->0 limits linearly independent
      for(int it=0;it<20;it++){Mat M;for(size_t k=0;k<un.size();k++){vector<S> row(na);for(int a=0;a<na;a++)row[a]=lead(ns[a][k],0);M.push_back(row);}
        Sol s=lsolve(M,vector<S>(M.size()));if(s.fr.empty())break;int f=s.fr[0];vector<S> v=ns[f];for(size_t q=0;q<s.piv.size();q++)for(size_t k=0;k<un.size();k++)v[k]=v[k]-s.R[q][f]*ns[s.piv[q]][k];rescale(v);ns[f]=v;}
      Mat M;vector<S> b;
      for(size_t k=0;k<F.un.size();k++){vector<S> row(na);auto&w=F.un[k];bool f=false;for(size_t r=0;r<un.size();r++)if(un[r].f==w.f&&un[r].a==w.a&&un[r].b==w.b&&un[r].c==w.c){f=true;for(int a=0;a<na;a++)row[a]=lead(ns[a][r],0);}S t=lead(u[k],-1);CHECK(f||exact0(t),"pole monomial outside J");M.push_back(row);b.push_back(t);}
      Sol s=lsolve(M,b);
      // evanescence test: restrict the pole field to the physical S^2 (w=0), tangential components only; sectors present
      string sect="";bool phys=false;{bool has[NE]={0};for(size_t k=0;k<F.un.size();k++)if(!exact0(b[k]))has[F.un[k].f]=true;
        if(F.odd)sect="A";else{if(has[P_])sect+="P";bool g=false;for(int f=1;f<NE;f++)g|=has[f];if(g)sect+="T";}
        for(int q=0;q<3;q++){S tt=si(2+3*q);S dd=sinv(si(1)+tt*tt);S y1=si(2)*tt*dd,z1=(si(1)-tt*tt)*dd; // zeta=zetabar=y1
          S vv[2][3]={{si(1),si(-1),S()},{z1,z1,-y1}};S pv,avv,au,bv[2],Tt[3];S cmp[NE];Pt pp{y1,z1};setpow(pp);
          for(size_t k=0;k<F.un.size();k++){Monv w=monv(F.un[k]);cmp[F.un[k].f]=cmp[F.un[k].f]+w.v*b[k];}
          if(F.odd){if(!isz(cmp[Au]))phys=true;for(int v2=0;v2<2;v2++){S x;for(int A=0;A<3;A++)x=x+cmp[A1+A]*vv[v2][A];if(!isz(x))phys=true;}}
          else{if(!isz(cmp[P_])||!isz(cmp[a_]))phys=true;for(int v2=0;v2<2;v2++){S x;for(int A=0;A<3;A++)x=x+cmp[b1+A]*vv[v2][A];if(!isz(x))phys=true;for(int v3=0;v3<2;v3++){S y;for(int A=0;A<3;A++)for(int B=0;B<3;B++)y=y+cmp[SI[A][B]]*vv[v2][A]*vv[v3][B];if(!isz(y))phys=true;}}}}}
      for(int a=0;a<na;a++){if(exact0(s.x[a])||isz(s.x[a]))continue;Fld T;{T.W=J;T.m=F.m;T.odd=F.odd;T.un=un;T.c.assign(un.size(),Coef(1));for(size_t k=0;k<un.size();k++)T.c[k][0]=ns[a][k];Wt[1]=si(J);map<int,Fld> none;NMASK=2;T=solveOrders(J,F.m,F.odd,1,none,nmax-n,&T);}
        done.push_back({n,{s.x[a],T}});
        int o=pr[i][2];NMASK=4;Wt[1]=si(J);Wt[2]=si(legs[o].l);Wt[3]=si(J+legs[o].l);map<int,Fld> sb;sb[1]=T;sb[2]=ext[o];vector<S> V=contract(sb,3,ext[3],legs[3].l,nmax-n,J+legs[o].l+legs[3].l);
        string ew="{";bool fw=true;for(size_t r=0;r<un.size();r++)if(!exact0(lead(ns[a][r],0))){ew+=(fw?"":",")+string("\"")+std::to_string(un[r].f)+":"+std::to_string(un[r].a)+","+std::to_string(un[r].b)+","+std::to_string(un[r].c)+"\":"+out(ns[a][r]);fw=false;}ew+="}";
        printf("%s{\"pair\":%d,\"n0\":%d,\"J\":%d,\"ch\":%d,\"na\":%d,\"odd\":%d,\"sect\":\"%s\",\"phys\":%d,\"r\":%s,\"eta\":%s,\"V\":[",first?"":",",i,n,J,F.m,na,F.odd,sect.c_str(),(int)phys,out(s.x[a]).c_str(),ew.c_str());first=false;for(size_t q=0;q<V.size();q++)printf("%s%s",q?",":"",out(V[q]).c_str());printf("]}");}
      fprintf(stderr,"pole pair %d n %d J %d nulldim %d %lds\n",i,n,J,na,(long)(time(0)-t0));}
    }
  printf("]");
#endif
  printf("}\n");return 0;}
