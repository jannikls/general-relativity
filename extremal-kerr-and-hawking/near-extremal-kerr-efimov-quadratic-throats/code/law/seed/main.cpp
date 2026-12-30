// Exact extremal throats of L = R - F^2 - beta C^2 (C^2 -> 2(Ric^2 - R^2/3), Gauss-Bonnet dropped) and their static axisymmetric weights.
// T = double or dd (double-double, ~31 digits). Hessians by second-order hyper-dual numbers: no finite differences.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <map>
#include <cstring>
using namespace std;
struct dd{double h,l;dd(double a=0,double b=0):h(a),l(b){}};
static inline dd qs(double a,double b){double s=a+b;return dd(s,b-(s-a));}
static inline dd ts(double a,double b){double s=a+b,v=s-a;return dd(s,(a-(s-v))+(b-v));}
static inline dd operator+(dd a,dd b){dd s=ts(a.h,b.h),t=ts(a.l,b.l);s.l+=t.h;s=qs(s.h,s.l);s.l+=t.l;return qs(s.h,s.l);}
static inline dd operator-(dd a){return dd(-a.h,-a.l);}
static inline dd operator-(dd a,dd b){return a+(-b);}
static inline dd operator*(dd a,dd b){double p=a.h*b.h,e=fma(a.h,b.h,-p);e+=a.h*b.l+a.l*b.h;return qs(p,e);}
static inline dd operator/(dd a,dd b){double q=a.h/b.h;dd r=a-b*dd(q);double q2=r.h/b.h;r=r-b*dd(q2);double q3=r.h/b.h;dd s=qs(q,q2);return s+dd(q3);}
static inline dd sqrtT(dd a){if(a.h<=0)return dd(a.h==0?0:NAN);double x=1/sqrt(a.h),ax=a.h*x;dd r=a-dd(ax)*dd(ax);dd y=dd(ax)+dd(r.h*x*.5);dd e=a-y*y;return y+e*dd(.5*x);}
static inline double sqrtT(double a){return sqrt(a);}
static inline double D(double a){return a;} static inline double D(dd a){return a.h;}
static inline void pr(double a){printf("%.17g",a);} 
static void pr(dd a){ // print ~30 digits
  if(a.h<0){printf("-");a=-a;} if(a.h==0){printf("0");return;} int e=(int)floor(log10(a.h)); dd p(1);dd ten(10);for(int i=0;i<abs(e);i++)p=p*ten; a=e>=0?a/p:a*p; if(a.h>=10){a=a/ten;e++;} if(a.h<1){a=a*ten;e--;}
  for(int i=0;i<30;i++){int d=(int)floor(a.h);if(d==(int)a.h&&a.h==d&&a.l<0)d--;if(d<0)d=0;if(d>9)d=9;printf("%d",d);if(i==0)printf(".");a=(a-dd(d))*ten;} printf("e%d",e);}
template<class T>struct HD{T f,a,b,c;HD(T x=T(0)):f(x),a(0),b(0),c(0){}HD(T x,T y,T z,T w):f(x),a(y),b(z),c(w){}HD(int i):f(T((double)i)),a(0),b(0),c(0){}};
template<class T>HD<T> operator+(const HD<T>&x,const HD<T>&y){return HD<T>(x.f+y.f,x.a+y.a,x.b+y.b,x.c+y.c);}
template<class T>HD<T> operator-(const HD<T>&x,const HD<T>&y){return HD<T>(x.f-y.f,x.a-y.a,x.b-y.b,x.c-y.c);}
template<class T>HD<T> operator*(const HD<T>&x,const HD<T>&y){return HD<T>(x.f*y.f,x.a*y.f+x.f*y.a,x.b*y.f+x.f*y.b,x.c*y.f+x.a*y.b+x.b*y.a+x.f*y.c);}
template<class T>HD<T> inv(const HD<T>&x){T i=T(1)/x.f,i2=i*i;return HD<T>(i,-(x.a*i2),-(x.b*i2),T(2)*x.a*x.b*i2*i-x.c*i2);}
template<class T>HD<T> sq(const HD<T>&x){T r=sqrtT(x.f),d=T(.5)/r;return HD<T>(r,x.a*d,x.b*d,x.c*d-x.a*x.b*d*T(.5)/x.f);}
template<class T>inline HD<T> mul(T k,const HD<T>&x){return HD<T>(k*x.f,k*x.a,k*x.b,k*x.c);}
// jets: fields q=0..7 : g_tt/r^2, g_tphi/r, g_phph, g_RR (R=ln r), g_Rx, g_xx, A_t/r, A_phi ; jet order: f, f_R, f_x, f_RR, f_Rx, f_xx
template<class T>HD<T> lag(const HD<T>J[8][6],T beta){
  typedef HD<T> H;int id[4][4]={{0,-1,-1,1},{-1,3,4,-1},{-1,4,5,-1},{1,-1,-1,2}};   // coords t,R,x,phi
  int w[8]={2,1,0,0,0,0,1,0};H g[4][4],dg[4][4][4],dd2[4][4][4][4];
  auto fill=[&](int q,H&v,H*d1,H(*d2)[4]){T s((double)w[q]);v=J[q][0];d1[1]=J[q][1]+mul(s,J[q][0]);d1[2]=J[q][2];d2[1][1]=J[q][3]+mul(T(2)*s,J[q][1])+mul(s*s,J[q][0]);d2[1][2]=J[q][4]+mul(s,J[q][2]);d2[2][1]=d2[1][2];d2[2][2]=J[q][5];};
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(id[a][b]>=0){H v,d1[4],d2[4][4];fill(id[a][b],v,d1,d2);g[a][b]=v;for(int c=0;c<4;c++){dg[c][a][b]=d1[c];for(int e=0;e<4;e++)dd2[c][e][a][b]=d2[c][e];}}
  H A[4],dA[4][4];{H v,d1[4],d2[4][4];fill(6,v,d1,d2);for(int c=0;c<4;c++)dA[c][0]=d1[c];H d3[4],d4[4][4];fill(7,v,d3,d4);for(int c=0;c<4;c++)dA[c][3]=d3[c];}
  H u[4][4];H d1=g[0][0]*g[3][3]-g[0][3]*g[0][3],d2=g[1][1]*g[2][2]-g[1][2]*g[1][2];H i1=inv(d1),i2=inv(d2);
  u[0][0]=g[3][3]*i1;u[3][3]=g[0][0]*i1;u[0][3]=H(0)-g[0][3]*i1;u[3][0]=u[0][3];u[1][1]=g[2][2]*i2;u[2][2]=g[1][1]*i2;u[1][2]=H(0)-g[1][2]*i2;u[2][1]=u[1][2];
  bool P[4]={0,1,1,0};auto nz=[&](int a,int b){return P[a]==P[b];};
  H Gl[4][4][4],G[4][4][4]; // Gl[c][a][b]=Gamma_{c,ab}
  for(int c=0;c<4;c++)for(int a=0;a<4;a++)for(int b=a;b<4;b++){if((P[a]+P[b]+P[c])%2)   {H s=dg[a][c][b]+dg[b][c][a]-dg[c][a][b];Gl[c][a][b]=mul(T(.5),s);Gl[c][b][a]=Gl[c][a][b];}}
  // parity: with two block types, Gamma_{c,ab} is nonzero only if an odd number of indices lies in the (R,x) block
  for(int c=0;c<4;c++)for(int a=0;a<4;a++)for(int b=a;b<4;b++){if((P[a]+P[b]+P[c])%2==0)continue;H s(0);for(int e=0;e<4;e++)if(nz(c,e))s=s+u[c][e]*Gl[e][a][b];G[c][a][b]=s;G[c][b][a]=s;}
  // R_{abcd} = 1/2(d_b d_c g_ad + d_a d_d g_bc - d_a d_c g_bd - d_b d_d g_ac) + g_ef (G^e_bc G^f_ad - G^e_bd G^f_ac)
  H Ric[4][4];
  for(int b=0;b<4;b++)for(int d=b;d<4;d++){if(!nz(b,d))continue;H s(0);
    for(int a=0;a<4;a++)for(int c=0;c<4;c++){if(!nz(a,c))continue;H r=dd2[b][c][a][d]+dd2[a][d][b][c]-dd2[a][c][b][d]-dd2[b][d][a][c];r=mul(T(.5),r);
      for(int e=0;e<4;e++){if((P[e]+P[b]+P[c])%2)r=r+Gl[e][b][c]*G[e][a][d];if((P[e]+P[b]+P[d])%2)r=r-Gl[e][b][d]*G[e][a][c];}
      s=s+u[a][c]*r;}
    Ric[b][d]=s;Ric[d][b]=s;}
  H M[4][4],R(0),R2(0);for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(nz(a,b)){H s(0);for(int c=0;c<4;c++)if(nz(a,c))s=s+u[a][c]*Ric[c][b];M[a][b]=s;}
  for(int a=0;a<4;a++){R=R+M[a][a];for(int b=0;b<4;b++)if(nz(a,b))R2=R2+M[a][b]*M[b][a];}
  H F[4][4],F2(0);for(int a=0;a<4;a++)for(int b=0;b<4;b++)F[a][b]=dA[a][b]-dA[b][a];
  H X[4][4];for(int a=0;a<4;a++)for(int b=0;b<4;b++){H s(0);for(int c=0;c<4;c++)if(nz(a,c))s=s+u[a][c]*F[c][b];X[a][b]=s;} // F^a_b
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)F2=F2-X[a][b]*X[b][a];
  H sg=sq((H(0)-d1)*d2);return sg*(R-F2-mul(T(2)*beta,R2-mul(T(1)/T(3),R*R)));}
// ---------- linear algebra
template<class T>struct Mat{int n,m;vector<T>a;Mat(int n=0,int m=0):n(n),m(m),a(n*m,T(0)){}T&operator()(int i,int j){return a[i*m+j];}};
template<class T>int solve(Mat<T>A,vector<T>&b,double*ld=0,int*sgn=0){int n=A.n,s=1;double L=0;for(int k=0;k<n;k++){int p=k;for(int i=k+1;i<n;i++)if(fabs(D(A(i,k)))>fabs(D(A(p,k))))p=i;if(p!=k){s=-s;for(int j=0;j<n;j++)swap(A(k,j),A(p,j));if(b.size())swap(b[k],b[p]);}
  T d=A(k,k);if(D(d)==0)return 0;L+=log(fabs(D(d)));if(D(d)<0)s=-s;for(int i=k+1;i<n;i++){T f=A(i,k)/d;if(D(f)==0)continue;for(int j=k+1;j<n;j++)A(i,j)=A(i,j)-f*A(k,j);if(b.size())b[i]=b[i]-f*b[k];}}
  if(b.size())for(int i=n-1;i>=0;i--){T t=b[i];for(int j=i+1;j<n;j++)t=t-A(i,j)*b[j];b[i]=t/A(i,i);}if(ld)*ld=L;if(sgn)*sgn=s;return 1;}
template<class T>void gauss(int N,vector<T>&x,vector<T>&w){x.assign(N,T(0));w=x;for(int i=0;i<N;i++){T z(cos(M_PI*(i+.75)/(N+.5)));T dp;for(int it=0;it<8;it++){T p0(1),p1=z;for(int k=2;k<=N;k++){T p2=(T(2*k-1)*z*p1-T(k-1)*p0)/T(k);p0=p1;p1=p2;}dp=T(N)*(z*p1-p0)/(z*z-T(1));z=z-p1/dp;}x[i]=z;w[i]=T(2)/((T(1)-z*z)*dp*dp);}}
// ---------- background: U = {Gam_i (even Legendre), G_i, b_i, w, k, e}, g_xx = w^2/(p G), gphph = p G, G(1)=w, A_phi = p b
template<class T>struct Bg{int n;T beta;vector<T>U;vector<T>xq,wq;vector<vector<T>>P,P1,P2;   // even Legendre basis on quadrature nodes x>0
  void setup(int n_,int Q){n=n_;vector<T>x,w;gauss<T>(2*Q,x,w);for(int i=0;i<Q;i++){xq.push_back(x[i]);wq.push_back(w[i]+w[i]);}
    for(int i=0;i<Q;i++){vector<T>p(2*n+2),d(2*n+2),s(2*n+2);T z=xq[i];p[0]=T(1);p[1]=z;d[0]=T(0);d[1]=T(1);s[0]=T(0);s[1]=T(0);for(int k=1;k<=2*n;k++){T a=T(2*k+1)/T(k+1),c=T(k)/T(k+1);p[k+1]=a*z*p[k]-c*p[k-1];d[k+1]=a*(p[k]+z*d[k])-c*d[k-1];s[k+1]=a*(T(2)*d[k]+z*s[k])-c*s[k-1];}
      vector<T>a,b,c;for(int j=0;j<n;j++){a.push_back(p[2*j]);b.push_back(d[2*j]);c.push_back(s[2*j]);}P.push_back(a);P1.push_back(b);P2.push_back(c);}}
  int dim(){return 3*n+3;}
  void loc(int i,const vector<T>&V,T*v){for(int q=0;q<3;q++){T a(0),b(0),c(0);for(int j=0;j<n;j++){a=a+V[q*n+j]*P[i][j];b=b+V[q*n+j]*P1[i][j];c=c+V[q*n+j]*P2[i][j];}v[3*q]=a;v[3*q+1]=b;v[3*q+2]=c;}for(int q=0;q<3;q++)v[9+q]=V[3*n+q];}
  static void jets(T x,const HD<T>*v,HD<T>J[8][6]){typedef HD<T>H;T p=T(1)-x*x;for(int q=0;q<8;q++)for(int d=0;d<6;d++)J[q][d]=H(0);
    auto pm=[&](const H*f,H*o){o[0]=mul(p,f[0]);o[1]=mul(p,f[1])-mul(T(2)*x,f[0]);o[2]=mul(p,f[2])-mul(T(4)*x,f[1])-mul(T(2),f[0]);};
    H g[3],B[3];pm(v+3,g);pm(v+6,B);H w=v[9],k=v[10],e=v[11];int ix[3]={0,2,5};
    H ig=inv(g[0]);H w2=w*w;H gx[3];gx[0]=w2*ig;gx[1]=H(0)-w2*g[1]*ig*ig;gx[2]=mul(T(2),w2*g[1]*g[1]*ig*ig*ig)-w2*g[2]*ig*ig;
    for(int d=0;d<3;d++){J[3][ix[d]]=v[d];J[0][ix[d]]=k*k*g[d]-v[d];J[1][ix[d]]=k*g[d];J[2][ix[d]]=g[d];J[5][ix[d]]=gx[d];J[7][ix[d]]=B[d];J[6][ix[d]]=k*B[d];}J[6][0]=J[6][0]+e;}
  // f and gradient/Hessian in U
  void eval(vector<T>&gr,Mat<T>&He,T&f){int N=dim();gr.assign(N,T(0));He=Mat<T>(N,N);f=T(0);
    for(int i=0;i<(int)xq.size();i++){T v[12];loc(i,U,v);T g1[12],h2[12][12],f0;for(int a=0;a<12;a++)for(int b=a;b<12;b++){HD<T>V[12],J[8][6];for(int q=0;q<12;q++)V[q]=HD<T>(v[q]);V[a].a=T(1);V[b].b=T(1);jets(xq[i],V,J);HD<T>L=lag<T>(J,beta);h2[a][b]=h2[b][a]=L.c;g1[a]=L.a;if(b==11)g1[11]=L.b;f0=L.f;}
      f=f+wq[i]*f0;vector<T>c[12];for(int q=0;q<3;q++)for(int d=0;d<3;d++){c[3*q+d].assign(N,T(0));for(int j=0;j<n;j++)c[3*q+d][q*n+j]=d==0?P[i][j]:d==1?P1[i][j]:P2[i][j];}for(int q=0;q<3;q++){c[9+q].assign(N,T(0));c[9+q][3*n+q]=T(1);}
      for(int a=0;a<12;a++)for(int r=0;r<N;r++){if(D(c[a][r])==0)continue;gr[r]=gr[r]+wq[i]*g1[a]*c[a][r];for(int b=0;b<12;b++){T t=wq[i]*h2[a][b]*c[a][r];for(int s=0;s<N;s++)if(D(c[b][s])!=0)He(r,s)=He(r,s)+t*c[b][s];}}}}
  void gr_guess(T s){T z=s*s,R=T(1)+z,q=sqrtT(fabs(D(T(1)-z))<1e-28?T(0):T(1)-z);U.assign(dim(),T(0));int Q=xq.size();   // GR throat, M=1: Gam=1+z x^2, G=R^2/Gam, w=R, k=2s/R ; A from M90 form
    for(int j=0;j<n;j++){T a(0),b(0),c(0);for(int i=0;i<Q;i++){T Gm=T(1)+z*xq[i]*xq[i];T nn=wq[i]*T(4*j+1)*T(.5)*P[i][j];a=a+nn*Gm;b=b+nn*R*R/Gm;c=c+nn*q*s/Gm;}U[j]=a;U[n+j]=b;U[2*n+j]=c;}U[3*n]=R;U[3*n+1]=T(2)*s/R;U[3*n+2]=q*(T(1)-z)/R;
  }
  // Newton for fixed charges J0,Q0: stationarity of J k + Q e - f, with Lagrange multiplier for G(1)=w
  double newton(T J0,T Q0,int it,bool verb=false){int N=dim();double res=1;for(int t=0;t<it;t++){vector<T>gr;Mat<T>He;T f;eval(gr,He,f);Mat<T>A(N+1,N+1);vector<T>b(N+1,T(0));vector<T>c(N,T(0));for(int j=0;j<n;j++)c[n+j]=T(1);c[3*n]=T(-1);T cv(0);for(int r=0;r<N;r++)cv=cv+c[r]*U[r];
      if(t==0&&lam0==false){lam=T(0);lam0=true;}
      for(int r=0;r<N;r++){for(int s=0;s<N;s++)A(r,s)=-He(r,s);A(r,N)=c[r];A(N,r)=c[r];T g=-gr[r]+lam*c[r];if(r==3*n+1)g=g+J0;if(r==3*n+2)g=g+Q0;b[r]=-g;}b[N]=-cv;res=0;for(auto&z:b)res=max(res,fabs(D(z)));if(!solve(A,b))return 1e9;double st=0;for(int r=0;r<N;r++){U[r]=U[r]+b[r];st=max(st,fabs(D(b[r])));}lam=lam+b[N];if(verb)fprintf(stderr,"  it%d res %.2e step %.2e\n",t,res,st);if(st<(sizeof(T)>8?1e-27:1e-12))break;if(!(st<1e3))return 1e9;}return res;}
  T lam=T(0);bool lam0=false;
};
// static axisymmetric weights: trial r^{-h}, test r^{-(1-h)}; de Donder term added; K(1/2) is real symmetric and singular iff D=(h-1/2)^2=0 is a weight
#include <thread>
template<class T>struct Wt{Bg<T>&B;int m,Q;vector<vector<T>>H,CR,Cx;vector<T>x,w,ph; // H: 48x48 per node ; CR,Cx: gauge condition on jets
  Wt(Bg<T>&b,int m_):B(b),m(m_){Q=B.xq.size();x=B.xq;w=B.wq;H.resize(Q);CR.resize(Q);Cx.resize(Q);vector<thread>th;int nt=max(1,atoi(getenv("NT")?getenv("NT"):"4"));
    for(int t=0;t<nt;t++)th.emplace_back([&,t](){for(int i=t;i<Q;i+=nt)node(i);});for(auto&t:th)t.join();}
  void node(int i){T v[12];B.loc(i,B.U,v);HD<T>V[12],J[8][6],J2[8][6];for(int q=0;q<12;q++)V[q]=HD<T>(v[q]);Bg<T>::jets(x[i],V,J);H[i].assign(48*48,T(0));
    for(int a=0;a<48;a++)for(int b=a;b<48;b++){for(int q=0;q<8;q++)for(int d=0;d<6;d++)J2[q][d]=HD<T>(J[q][d].f);J2[a/6][a%6].a=T(1);J2[b/6][b%6].b=T(1);T c=lag<T>(J2,B.beta).c;H[i][a*48+b]=c;H[i][b*48+a]=c;}
    // gauge condition C_a=nabla^b h_ab-1/2 d_a h, a=R,x, linear in the metric jets
    const int ww[6]={2,1,0,0,0,0},ia[6]={0,0,3,1,1,2},ib[6]={0,3,3,1,2,2};T g[4][4],dg[4][4][4];for(int a=0;a<4;a++)for(int b=0;b<4;b++){g[a][b]=T(0);for(int c=0;c<4;c++)dg[c][a][b]=T(0);}
    for(int q=0;q<6;q++){int a=ia[q],b=ib[q];g[a][b]=g[b][a]=J[q][0].f;dg[1][a][b]=dg[1][b][a]=T(ww[q])*J[q][0].f+J[q][1].f;dg[2][a][b]=dg[2][b][a]=J[q][2].f;}
    T u[4][4];for(int a=0;a<4;a++)for(int b=0;b<4;b++)u[a][b]=T(0);T d1=g[0][0]*g[3][3]-g[0][3]*g[0][3];u[0][0]=g[3][3]/d1;u[3][3]=g[0][0]/d1;u[0][3]=u[3][0]=-g[0][3]/d1;u[1][1]=T(1)/g[1][1];u[2][2]=T(1)/g[2][2];
    T G[4][4][4];for(int c=0;c<4;c++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){T s(0);for(int e=0;e<4;e++)s=s+u[c][e]*(dg[a][e][b]+dg[b][e][a]-dg[e][a][b]);G[c][a][b]=T(.5)*s;}
    CR[i].assign(48,T(0));Cx[i].assign(48,T(0));T sg=sqrtT(-d1*g[1][1]*g[2][2]);
    for(int q=0;q<6;q++)for(int d=0;d<3;d++){T h[4][4],dh[4][4][4];for(int a=0;a<4;a++)for(int b=0;b<4;b++){h[a][b]=T(0);for(int c=0;c<4;c++)dh[c][a][b]=T(0);}int a=ia[q],b=ib[q];
      if(d==0){h[a][b]=h[b][a]=T(1);dh[1][a][b]=dh[1][b][a]=T(ww[q]);}else dh[d][a][b]=dh[d][b][a]=T(1);
      for(int f=1;f<=2;f++){T s(0);for(int b1=0;b1<4;b1++)for(int c=0;c<4;c++){if(D(u[b1][c])==0)continue;T t=dh[c][f][b1];for(int e=0;e<4;e++)t=t-G[e][c][f]*h[e][b1]-G[e][c][b1]*h[f][e];t=t-T(.5)*dh[f][b1][c];
          for(int e=0;e<4;e++)t=t+T(.5)*(G[e][f][b1]*h[e][c]+G[e][f][c]*h[b1][e]);s=s+u[b1][c]*t;}   // nabla_f h = g^{bc} nabla_f h_bc
        (f==1?CR:Cx)[i][q*6+d]=s*sqrtT(sg*u[f][f]);}}}
  // basis: type 0 g_tt P,1 g_tph pP,2 (g_phph pP, g_xx P/p),3 g_RR P,4 g_Rx odd,5 g_xx P,6 A_t P,7 A_ph pP
  int dim(){return 8*m;}
  void fun(int ty,int j,T z,T o[8][3]){for(int q=0;q<8;q++)for(int d=0;d<3;d++)o[q][d]=T(0);int k=ty==4?2*j+1:2*j;T p0(1),p1=z,d0(0),d1(1),s0(0),s1(0);if(k==0){}else for(int l=1;l<k;l++){T a=T(2*l+1)/T(l+1),c=T(l)/T(l+1);T p2=a*z*p1-c*p0,d2=a*(p1+z*d1)-c*d0,s2=a*(T(2)*d1+z*s1)-c*s0;p0=p1;p1=p2;d0=d1;d1=d2;s0=s1;s1=s2;}T f=k?p1:p0,f1=k?d1:d0,f2=k?s1:s0;
    T p=T(1)-z*z;auto pm=[&](T*r){r[0]=p*f;r[1]=p*f1-T(2)*z*f;r[2]=p*f2-T(4)*z*f1-T(2)*f;};auto pl=[&](T*r){r[0]=f;r[1]=f1;r[2]=f2;};
    if(ty==0)pl(o[0]);if(ty==1)pm(o[1]);if(ty==2){pm(o[2]);T i=T(1)/p,i1=T(2)*z*i*i,i2=(T(2)+T(6)*z*z)*i*i*i;o[5][0]=f*i;o[5][1]=f1*i+f*i1;o[5][2]=f2*i+T(2)*f1*i1+f*i2;}if(ty==3)pl(o[3]);if(ty==4)pl(o[4]);if(ty==5)pl(o[5]);if(ty==6)pl(o[6]);if(ty==7)pm(o[7]);}
  Mat<T> K(T h,T gf){int N=dim();Mat<T>A(N,N);T hs=T(1)-h;for(int i=0;i<Q;i++){vector<vector<T>>jt(N,vector<T>(48,T(0))),js=jt;for(int r=0;r<N;r++){T o[8][3];fun(r/m,r%m,x[i],o);for(int q=0;q<8;q++){if(D(o[q][0])==0&&D(o[q][1])==0&&D(o[q][2])==0)continue;for(int t=0;t<2;t++){T y=t?hs:h;auto&J=t?js[r]:jt[r];J[q*6]=o[q][0];J[q*6+1]=-y*o[q][0];J[q*6+2]=o[q][1];J[q*6+3]=y*y*o[q][0];J[q*6+4]=-y*o[q][1];J[q*6+5]=o[q][2];}}}
      vector<vector<int>>nzv(N);for(int r=0;r<N;r++)for(int a=0;a<48;a++)if(D(jt[r][a])!=0||D(js[r][a])!=0)nzv[r].push_back(a);
      for(int c=0;c<N;c++){vector<T>y(48,T(0));T gR(0),gx(0);for(int b:nzv[c]){for(int a=0;a<48;a++)y[a]=y[a]+H[i][a*48+b]*jt[c][b];gR=gR+CR[i][b]*jt[c][b];gx=gx+Cx[i][b]*jt[c][b];}
        for(int r=0;r<N;r++){T s(0),hR(0),hx(0);for(int a:nzv[r]){s=s+js[r][a]*y[a];hR=hR+CR[i][a]*js[r][a];hx=hx+Cx[i][a]*js[r][a];}A(r,c)=A(r,c)+w[i]*(s-gf*(hR*gR+hx*gx));}}}
    return A;}
};
template<class T>void charges(int n,int Q,T s,T&J0,T&Q0,double&res){Bg<T>b;b.beta=T(0);b.setup(n,Q);b.gr_guess(s);vector<T>g;Mat<T>H;T f;b.eval(g,H,f);J0=g[3*n+1];Q0=g[3*n+2];res=0;T l=-g[3*n];for(int j=0;j<2*n;j++){T c=j>=n?l:T(0);res=max(res,fabs(D(g[j]-c)));}for(int j=2*n;j<3*n;j++)res=max(res,fabs(D(g[j])));}
template<class T>struct Prob{int n,Q,m;Bg<T>b;bool init=false;
  Prob(int n_,int Q_,int m_):n(n_),Q(Q_),m(m_){b.setup(n,Q);}
  // solve background at (s,mu) by Newton from the current solution (or GR guess)
  double bg(T s,T mu,bool verb=false){T J0,Q0;double r;charges<T>(n,Q,s,J0,Q0,r);b.beta=T(1)/(T(2)*mu*mu);if(!init){b.gr_guess(s);init=true;}double e=b.newton(J0,Q0,14,verb);if(verb)fprintf(stderr,"GR residual %.1e newton %.1e k=%.15g w=%.15g\n",r,e,D(b.U[3*n+1]),D(b.U[3*n]));return e;}
};
// smallest eigenvalue of the diagonally scaled symmetric matrix K(1/2), by inverse iteration
template<class T>T smallest(Mat<T>&K,vector<T>&dg,vector<T>&x,int it=0){int N=K.n;if(dg.empty())for(int i=0;i<N;i++)dg.push_back(T(1/sqrt(fabs(D(K(i,i))))));Mat<T>A(N,N);for(int i=0;i<N;i++)for(int j=0;j<N;j++)A(i,j)=T(.5)*(K(i,j)+K(j,i))*dg[i]*dg[j];
  if(x.empty()){for(int i=0;i<N;i++)x.push_back(T(1./(1+i%7)));it=40;}if(!it)it=6;T l(0);
  // factor once (LU with pivoting kept simple: solve repeatedly through the explicit inverse action)
  vector<int>pv(N);Mat<T>L=A;for(int k=0;k<N;k++){int p=k;for(int i=k+1;i<N;i++)if(fabs(D(L(i,k)))>fabs(D(L(p,k))))p=i;pv[k]=p;if(p!=k)for(int j=0;j<N;j++)swap(L(k,j),L(p,j));for(int i=k+1;i<N;i++){T f=L(i,k)/L(k,k);L(i,k)=f;for(int j=k+1;j<N;j++)L(i,j)=L(i,j)-f*L(k,j);}}
  for(int t=0;t<it;t++){vector<T>b=x;for(int k=0;k<N;k++)if(pv[k]!=k)swap(b[k],b[pv[k]]);for(int i=0;i<N;i++)for(int j=0;j<i;j++)b[i]=b[i]-L(i,j)*b[j];for(int i=N-1;i>=0;i--){for(int j=i+1;j<N;j++)b[i]=b[i]-L(i,j)*b[j];b[i]=b[i]/L(i,i);}
    T n2(0),xb(0);for(int i=0;i<N;i++){n2=n2+b[i]*b[i];xb=xb+x[i]*b[i];}T nn=sqrtT(n2);T xx(0);for(int i=0;i<N;i++)xx=xx+x[i]*x[i];l=xx/xb;for(int i=0;i<N;i++)x[i]=b[i]/nn;}
  vector<T>y(N,T(0));T r(0);for(int i=0;i<N;i++){for(int j=0;j<N;j++)y[i]=y[i]+A(i,j)*x[j];r=r+x[i]*y[i];}return r;}
template<class T>struct Bnd{Prob<T>P;int m;vector<T>dg,x;Bnd(int n,int Q,int m_):P(n,Q,m_),m(m_){}
  bool lam(T s,T mu,T&l,double&e){vector<T>U0=P.b.U;T l0=P.b.lam;e=P.bg(s,mu);if(!(e<1e-6)){P.b.U=U0;P.b.lam=l0;return false;}Wt<T>W(P.b,m);Mat<T>K=W.K(T(.5),T(.5));l=smallest(K,dg,x);return true;}
};
// follow the curve lambda(z=1-s^2, mu)=0 on the Kerr-connected sheet: lobe n Q m mu0 dmu steps  (prints mu, z, s)
template<class T>struct Lobe{Bnd<T>B;Lobe(int n,int Q,int m):B(n,Q,m){}
  bool f(T z,T mu,T&l){double e;return B.lam(sqrtT(T(1)-z),mu,l,e);}
  bool zero(T mu,T z0,T dz,T&z,double tol){T l0,l1;T a=z0,b=z0+dz;if(!f(a,mu,l0)||!f(b,mu,l1))return false;for(int t=0;t<16;t++){if(D(l1-l0)==0)break;T c=b-l1*(b-a)/(l1-l0);a=b;l0=l1;b=c;if(!f(b,mu,l1))return false;if(fabs(D(b-a))<tol)break;}z=b;return true;}
};

// Continuation predictor adapted only as a low-precision initial guess.
int main(){
 Lobe<double> L(14,24,9);double e,l,z=0,zp=0; L.B.lam(1.,.341,l,e);
 for(int k=0;k<=35;k++){
  double mu=.341+(1.03370800917-.341)*k/35,g=k>1?2*z-zp:z,zn;
  if(!L.zero(mu,g,k?1e-6:1e-4,zn,1e-13))return 1;
  zp=z;z=zn;
 }
 printf("PATH %.10g\n",sqrt(1-z));
 for(double x:L.B.P.b.U)printf("%.17g\n",x);
 printf("%.17g\n",L.B.P.b.lam);
}
