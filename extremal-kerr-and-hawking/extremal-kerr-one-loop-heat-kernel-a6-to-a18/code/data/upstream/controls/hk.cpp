// hk.cpp : exact DeWitt recursion over F_p.  Riemann normal coordinates at a generic point, truncated power series in 4 variables,
// diagonal heat-kernel coefficients tr a_n(x,x) of -Box on scalars, vectors and Dirac spinors.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
using namespace std; typedef uint64_t u64; typedef unsigned __int128 u128; typedef vector<u64> S;
u64 P=288230376151711717ULL; // < 2^58 , set in main
static inline u64 ad(u64 a,u64 b){u64 c=a+b;return c>=P?c-P:c;} static inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+P-b;} static inline u64 mu(u64 a,u64 b){return (u128)a*b%P;}
u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mu(r,a);a=mu(a,a);e>>=1;}return r;} u64 iv(u64 a){if(!a){fprintf(stderr,"inv0\n");exit(3);}return pw(a,P-2);}
u64 fi(long a){return a>=0?(u64)a%P:P-(u64)(-a)%P;}
bool isqr(u64 a){return a==0||pw(a,(P-1)/2)==1;}
u64 sq(u64 a){ if(!a)return 0; u64 q=P-1;int s=0;while(!(q&1)){q>>=1;s++;} u64 z=2;while(isqr(z))z++; u64 m=s,c=pw(z,q),t=pw(a,q),r=pw(a,(q+1)/2); while(t!=1){u64 i=0,tt=t;while(tt!=1){tt=mu(tt,tt);i++;} u64 b=c;for(u64 k=0;k<m-i-1;k++)b=mu(b,b); m=i;c=mu(b,b);t=mu(t,c);r=mu(r,b);} return r;}
int DM,NM; vector<array<int,4>> mon; vector<int> dg_,st; vector<int> row; vector<size_t> off; vector<int> look; vector<array<int,4>> dn;
int ix(const array<int,4>&e){int b=DM+1;return look[((e[0]*b+e[1])*b+e[2])*b+e[3]];}
void init(int D){DM=D;int b=D+1;look.assign(b*b*b*b,-1);for(int d=0;d<=D;d++){st.push_back(mon.size());for(int i=d;i>=0;i--)for(int j=d-i;j>=0;j--)for(int k=d-i-j;k>=0;k--){array<int,4>e={i,j,k,d-i-j-k};look[((e[0]*b+e[1])*b+e[2])*b+e[3]]=mon.size();mon.push_back(e);dg_.push_back(d);}} st.push_back(mon.size());NM=mon.size();
 for(int i=0;i<NM;i++){off.push_back(row.size());int m=st[D-dg_[i]+1];for(int j=0;j<m;j++){array<int,4>e;for(int k=0;k<4;k++)e[k]=mon[i][k]+mon[j][k];row.push_back(ix(e));} array<int,4>d;for(int k=0;k<4;k++){array<int,4>e=mon[i];if(e[k]){e[k]--;d[k]=ix(e);}else d[k]=-1;}dn.push_back(d);}}
vector<u128> acc; void az(int d){fill(acc.begin(),acc.begin()+st[d+1],(u128)0);} 
void am(const S&a,const S&b,int d){for(int i=0;i<st[d+1];i++)if(a[i]){const int*r=&row[off[i]];int m=st[d-dg_[i]+1];u64 x=a[i];for(int j=0;j<m;j++)acc[r[j]]+=(u128)x*b[j];}}
void ar(S&o,int d){o.assign(NM,0);for(int i=0;i<st[d+1];i++)o[i]=acc[i]%P;}
S mul(const S&a,const S&b,int d){az(d);am(a,b,d);S o;ar(o,d);return o;}
S add(const S&a,const S&b){S o(NM);for(int i=0;i<NM;i++)o[i]=ad(a[i],b[i]);return o;} S sub(const S&a,const S&b){S o(NM);for(int i=0;i<NM;i++)o[i]=sb(a[i],b[i]);return o;}
S scl(const S&a,u64 c){S o(NM);for(int i=0;i<NM;i++)o[i]=a[i]?mu(a[i],c):0;return o;} S cst(u64 c){S o(NM,0);o[0]=c;return o;}
S der(const S&a,int k){S o(NM,0);for(int i=0;i<NM;i++)if(a[i]&&dn[i][k]>=0)o[dn[i][k]]=mu(a[i],mon[i][k]);return o;}
S eul(const S&a){S o(NM);for(int i=0;i<NM;i++)o[i]=a[i]?mu(a[i],dg_[i]):0;return o;}
// inverse and power by Newton-free degree recursion
S inv(const S&a,int d){u64 c=iv(a[0]);S o=cst(c);for(int n=1;n<=d;n=2*n){int e=min(2*n-1,d);S t=mul(a,o,e);t=scl(t,P-1);t[0]=ad(t[0],2);o=mul(o,t,e);if(e==d&&2*n>d)break;} S t=mul(a,o,d);for(int i=1;i<st[d+1];i++)if(t[i]){t=scl(t,P-1);t[0]=ad(t[0],2);o=mul(o,t,d);break;} return o;}
S powr(const S&h,u64 al,int d){ // h(0)=1, h^al
 S f=cst(1);for(int k=1;k<=d;k++){ // k f_k = sum_{j=1..k} (al*j-(k-j)) h_j f_{k-j}
  az(k);for(int i=st[1];i<st[k+1];i++)if(h[i]){int j=dg_[i];u64 x=mu(h[i],sb(mu(al,j),k-j));const int*r=&row[off[i]];for(int q=st[k-j];q<st[k-j+1];q++)acc[r[q]]+=(u128)x*f[q];}
  u64 c=iv(k);for(int i=st[k];i<st[k+1];i++)f[i]=mu(acc[i]%P,c);}
 return f;}
struct Du{S v,a,b;}; // value, d/dq1, d/dq2
Du operator+(const Du&x,const Du&y){return{add(x.v,y.v),add(x.a,y.a),add(x.b,y.b)};} Du sc(const Du&x,u64 c){return{scl(x.v,c),scl(x.a,c),scl(x.b,c)};} int dd;
Du operator*(const Du&x,const Du&y){Du o;o.v=mul(x.v,y.v,dd);az(dd);am(x.a,y.v,dd);am(x.v,y.a,dd);ar(o.a,dd);az(dd);am(x.b,y.v,dd);am(x.v,y.b,dd);ar(o.b,dd);return o;}
Du dinv(const Du&x){Du o;o.v=inv(x.v,dd);S t=scl(mul(o.v,o.v,dd),P-1);o.a=mul(t,x.a,dd);o.b=mul(t,x.b,dd);return o;} Du dc(u64 c){return{cst(c),S(NM,0),S(NM,0)};}
typedef vector<vector<S>> M; M mz(int n){return M(n,vector<S>(n,S(NM,0)));}
u64 MM,AA; int kind; // 0 Kerr, 1 S2xS2, 2 S3xR
void metric(const S&q1,const S&q2,int d,vector<vector<Du>>&g){dd=d;S o=cst(1),z(NM,0);Du r={q1,o,z},x={q2,z,o};Du Z=dc(0);g.assign(4,vector<Du>(4,Z));Du one=dc(1);
 if(kind==0){Du r2=r*r,x2=x*x,Sg=r2+sc(x2,mu(AA,AA)),X=one+sc(x2,P-1),Dl=r2+sc(r,fi(-2)*(u128)MM%P)+dc(mu(AA,AA)),iS=dinv(Sg);Du f=r*iS;u64 tm=mu(2,MM);
  g[0][0]=dc(P-1)+sc(f,tm);Du fX=f*X;g[0][3]=g[3][0]=sc(fX,mu(P-1,mu(tm,AA)));g[3][3]=X*(r2+dc(mu(AA,AA))+sc(fX,mu(tm,mu(AA,AA))));g[1][1]=Sg*dinv(Dl);g[2][2]=Sg*dinv(X);}
 else if(kind==1){Du X1=one+sc(r*r,P-1),X2=one+sc(x*x,P-1);g[0][0]=X1;g[1][1]=dinv(X1);g[2][2]=dinv(X2);g[3][3]=X2;}
 else {Du u=r;Du w=one+sc(u,P-1);g[0][0]=u;g[3][3]=w;g[1][1]=dinv(sc(u*w,4));g[2][2]=one;}}
void matmulS(const M&a,const M&b,M&o,int d){int n=a.size();for(int i=0;i<n;i++)for(int j=0;j<n;j++){az(d);for(int k=0;k<n;k++)am(a[i][k],b[k][j],d);ar(o[i][j],d);}}
bool zero(const S&a){for(u64 x:a)if(x)return false;return true;}
typedef vector<vector<u64>> K;
int main(int c,char**v){ // hk kind nmax npts seed prime M a doSpin
 kind=atoi(v[1]);int nmax=atoi(v[2]),np=atoi(v[3]);u64 seed=strtoull(v[4],0,10);P=strtoull(v[5],0,10);MM=strtoull(v[6],0,10);AA=strtoull(v[7],0,10);int bun=atoi(v[8]);
 int D=2*nmax;init(D+1);acc.resize(NM); u64 x_=seed*0x9E3779B97F4A7C15ULL+12345;auto rnd=[&](){x_^=x_<<13;x_^=x_>>7;x_^=x_<<17;return x_%P;};for(int i=0;i<20;i++)rnd();
 u64 I=sq(P-1),half=iv(2);
 for(int pt=0;pt<np;){u64 q10=rnd(),q20=rnd();vector<vector<Du>>g;metric(cst(q10),cst(q20),0,g);K g0(4,vector<u64>(4));for(int i=0;i<4;i++)for(int j=0;j<4;j++)g0[i][j]=g[i][j].v[0];
  // diagonalise g0 = L D L^T for the block (0,3)
  u64 l30=mu(g0[3][0],iv(g0[0][0]));u64 Dg[4]={g0[0][0],g0[1][1],g0[2][2],sb(g0[3][3],mu(l30,g0[0][3]))};bool ok=true;for(int i=0;i<4;i++)ok=ok&&Dg[i]&&isqr(Dg[i]);if(!ok)continue;
  u64 dt=iv(sb(mu(g0[0][0],g0[3][3]),mu(g0[0][3],g0[0][3])));K gi(4,vector<u64>(4,0));gi[0][0]=mu(g0[3][3],dt);gi[3][3]=mu(g0[0][0],dt);gi[0][3]=gi[3][0]=mu(P-g0[0][3],dt);gi[1][1]=iv(g0[1][1]);gi[2][2]=iv(g0[2][2]);
  // exponential map y(v)
  vector<S> y(4,S(NM,0));y[1][0]=q10;y[2][0]=q20;for(int i=0;i<4;i++){array<int,4>e={0,0,0,0};e[i]=1;y[i][ix(e)]=1;}
  for(int k=2;k<=D+1;k++){metric(y[1],y[2],k-1,g);vector<S>u(4);for(int i=0;i<4;i++)u[i]=eul(y[i]);vector<S>rh(4,S(NM,0));
   for(int w=0;w<2;w++){az(k);for(int i=0;i<4;i++)for(int j=0;j<4;j++){const S&dgw=w?g[i][j].b:g[i][j].a;if(zero(dgw))continue;S t=mul(u[i],u[j],k);S t2=mul(dgw,t,k);for(int q=st[k];q<st[k+1];q++)rh[1+w][q]=ad(rh[1+w][q],t2[q]);}
    u64 f=mu(half,iv(k-1));for(int q=st[k];q<st[k+1];q++)rh[1+w][q]=mu(rh[1+w][q],f);}
   for(int i=0;i<4;i++){for(int j=0;j<4;j++)if(!zero(g[i][j].v)){S t=mul(g[i][j].v,u[j],k);for(int q=st[k];q<st[k+1];q++)rh[i][q]=sb(rh[i][q],t[q]);}}
   u64 ik=iv(k);for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(gi[i][j])for(int q=st[k];q<st[k+1];q++)y[i][q]=ad(y[i][q],mu(mu(gi[i][j],rh[j][q]),ik));}
  metric(y[1],y[2],D,g);M J=mz(4),G=mz(4);for(int i=0;i<4;i++)for(int j=0;j<4;j++)J[i][j]=der(y[i],j);
  {M gv=mz(4),T=mz(4),Jt=mz(4);for(int i=0;i<4;i++)for(int j=0;j<4;j++){gv[i][j]=g[i][j].v;Jt[i][j]=J[j][i];}matmulS(gv,J,T,D);matmulS(Jt,T,G,D);}
  // Gauss lemma check
  for(int i=0;i<4;i++){S t(NM,0);for(int j=0;j<4;j++){array<int,4>e={0,0,0,0};e[j]=1;S vj(NM,0);vj[ix(e)]=1;t=add(t,mul(G[i][j],vj,D));}for(int j=0;j<4;j++){array<int,4>e={0,0,0,0};e[j]=1;t[ix(e)]=sb(t[ix(e)],g0[i][j]);}if(!zero(t)){printf("GAUSS FAIL\n");return 4;}}
  // inverse metric and determinant by Gauss-Jordan
  M A=G,H=mz(4);for(int i=0;i<4;i++)H[i][i]=cst(1);S det=cst(1);for(int k=0;k<4;k++){det=mul(det,A[k][k],D);S pi=inv(A[k][k],D);for(int j=0;j<4;j++){A[k][j]=mul(A[k][j],pi,D);H[k][j]=mul(H[k][j],pi,D);}for(int i=0;i<4;i++)if(i!=k&&!zero(A[i][k])){S f=A[i][k];for(int j=0;j<4;j++){A[i][j]=sub(A[i][j],mul(f,A[k][j],D));H[i][j]=sub(H[i][j],mul(f,H[k][j],D));}}}
  det=scl(det,iv(det[0]));u64 qt=iv(4);S q=powr(det,P-qt,D),qi=powr(det,qt,D); // q=Delta^{1/2}
  // V = -q d_i(H^{ij} d_j (1/q))
  S Vp(NM,0);for(int i=0;i<4;i++){S t(NM,0);for(int j=0;j<4;j++)if(!zero(H[i][j]))t=add(t,mul(H[i][j],der(qi,j),D-1));Vp=add(Vp,der(t,i));}Vp=scl(mul(q,Vp,D-2),P-1);
  // Christoffel  Gam[i] = matrix (j,k)
  vector<M> Ga(4,mz(4));{vector<vector<vector<S>>> dG(4,vector<vector<S>>(4,vector<S>(4)));for(int l=0;l<4;l++)for(int i=0;i<4;i++)for(int j=0;j<4;j++)dG[l][i][j]=der(G[i][j],l);
   for(int i=0;i<4;i++)for(int k=i;k<4;k++){vector<S>lo(4);for(int l=0;l<4;l++)lo[l]=scl(sub(add(dG[i][l][k],dG[k][l][i]),dG[l][i][k]),half);for(int j=0;j<4;j++){az(D-1);for(int l=0;l<4;l++)am(H[j][l],lo[l],D-1);S o;ar(o,D-1);Ga[i][j][k]=o;Ga[k][j][i]=o;}}}
  printf("PT %llu %llu",(unsigned long long)q10,(unsigned long long)q20);
  for(int b=0;b<3;b++){if(!((bun>>b)&1))continue;int n=b==0?1:4;vector<M> C(4,mz(n));
   if(b==1)C=Ga;
   if(b==2){ // spin connection in the symmetric frame
    M N=mz(4),Sq=mz(4);for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<4;k++)if(gi[i][k])N[i][j]=add(N[i][j],scl(G[k][j],gi[i][k]));for(int i=0;i<4;i++)Sq[i][i]=cst(1);
    for(int k=1;k<=D;k++){M T=mz(4);matmulS(Sq,Sq,T,k);for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int s=st[k];s<st[k+1];s++)Sq[i][j][s]=mu(sb(N[i][j][s],T[i][j][s]),half);}
    M A=Sq,Si=mz(4);for(int i=0;i<4;i++)Si[i][i]=cst(1);for(int k=0;k<4;k++){S pi=inv(A[k][k],D);for(int j=0;j<4;j++){A[k][j]=mul(A[k][j],pi,D);Si[k][j]=mul(Si[k][j],pi,D);}for(int i=0;i<4;i++)if(i!=k&&!zero(A[i][k])){S f=A[i][k];for(int j=0;j<4;j++){A[i][j]=sub(A[i][j],mul(f,A[k][j],D));Si[i][j]=sub(Si[i][j],mul(f,Si[k][j],D));}}}
    // Euclidean gammas, Weyl basis
    typedef vector<vector<u64>> K4;auto Zz=K4(4,vector<u64>(4,0));vector<K4>E(4,Zz);u64 mI=P-I,m1=P-1; // E_k=[[0,-i s_k],[i s_k,0]], E_3=[[0,1],[1,0]]
    u64 sg[3][2][2]={{{0,1},{1,0}},{{0,mI},{I,0}},{{1,0},{0,m1}}};for(int k=0;k<3;k++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){E[k][i][2+j]=mu(mI,sg[k][i][j]);E[k][2+i][j]=mu(I,sg[k][i][j]);}for(int i=0;i<2;i++)E[3][i][2+i]=E[3][2+i][i]=1;
    vector<K4> gl(4,Zz),gu(4,Zz);u64 r[4];for(int i=0;i<4;i++)r[i]=sq(Dg[i]);for(int i=0;i<4;i++)for(int a=0;a<4;a++)for(int d=0;d<4;d++)gl[i][a][d]=mu(r[i],E[i][a][d]);for(int a=0;a<4;a++)for(int d=0;d<4;d++)gl[3][a][d]=ad(gl[3][a][d],mu(l30,gl[0][a][d]));
    for(int i=0;i<4;i++)for(int k=0;k<4;k++)if(gi[i][k])for(int a=0;a<4;a++)for(int d=0;d<4;d++)gu[i][a][d]=ad(gu[i][a][d],mu(gi[i][k],gl[k][a][d]));
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int a=0;a<4;a++)for(int d=0;d<4;d++){u64 t=0;for(int k=0;k<4;k++)t=ad(t,ad(mu(gl[i][a][k],gl[j][k][d]),mu(gl[j][a][k],gl[i][k][d])));if(t!=(a==d?mu(2,g0[i][j]):0)){printf("CLIFFORD FAIL\n");return 5;}}
    for(int i=0;i<4;i++){M T=mz(4),W=mz(4);matmulS(Ga[i],Si,T,D-1);for(int j=0;j<4;j++)for(int k=0;k<4;k++)T[j][k]=add(T[j][k],der(Si[j][k],i));matmulS(Sq,T,W,D-1); // W^a_b
     u64 q4=iv(4);for(int a=0;a<4;a++)for(int bb=0;bb<4;bb++){K4 pr=Zz;for(int s=0;s<4;s++)for(int t=0;t<4;t++)for(int k=0;k<4;k++)pr[s][t]=ad(pr[s][t],mu(gl[a][s][k],gu[bb][k][t]));for(int s=0;s<4;s++)for(int t=0;t<4;t++)if(pr[s][t])C[i][s][t]=add(C[i][s][t],scl(W[a][bb],mu(q4,pr[s][t])));}}}
   // radial part  R = v^i C_i , zero blocks for speed
   auto nz=[&](const M&m){vector<vector<char>>z(n,vector<char>(n));for(int i=0;i<n;i++)for(int j=0;j<n;j++)z[i][j]=!zero(m[i][j]);return z;};
   vector<vector<vector<char>>> cz;for(int i=0;i<4;i++)cz.push_back(nz(C[i]));
   M R=mz(n);for(int i=0;i<4;i++){array<int,4>e={0,0,0,0};e[i]=1;S vi(NM,0);vi[ix(e)]=1;for(int a=0;a<n;a++)for(int d=0;d<n;d++)if(cz[i][a][d])R[a][d]=add(R[a][d],mul(vi,C[i][a][d],D));}auto rz=nz(R);
   auto solve=[&](const M&rhs,int nn,int d){M a=mz(n);for(int k=0;k<=d;k++){if(nn+k==0){for(int i=0;i<n;i++)a[i][i][0]=1;continue;}u64 f=iv(nn+k);for(int i=0;i<n;i++)for(int j=0;j<n;j++){az(k);for(int l=0;l<n;l++)if(rz[i][l])for(int s=0;s<st[k];s++)if(R[i][l][s]){const int*r=&row[off[s]];int e=k-dg_[s];u64 x=R[i][l][s];for(int t=st[e];t<st[e+1];t++)acc[r[t]]+=(u128)x*a[l][j][t];}
      // highest-degree R times a^{(0)}
      for(int l=0;l<n;l++)if(rz[i][l]&&k>0)for(int s=st[k];s<st[k+1];s++)if(R[i][l][s])acc[s]+=(u128)R[i][l][s]*a[l][j][0];
      for(int s=st[k];s<st[k+1];s++)a[i][j][s]=mu(sb(rhs[i][j][s],acc[s]%P),f);}}return a;};
   auto cov=[&](const M&a,int i,int d){M o=mz(n);for(int x=0;x<n;x++)for(int z=0;z<n;z++){az(d);bool any=false;for(int l=0;l<n;l++)if(cz[i][x][l]){am(C[i][x][l],a[l][z],d);any=true;}S t(NM,0);if(any)ar(t,d);S w=der(a[x][z],i);for(int s=st[d+1];s<NM;s++)w[s]=0;o[x][z]=add(t,w);}return o;};
   M a=solve(mz(n),0,D);printf(" B%d",b);
   for(int m=1;m<=nmax;m++){int d=2*(nmax-m);vector<M>da(4),fl(4,mz(n));for(int i=0;i<4;i++)da[i]=cov(a,i,d+1);M rhs=mz(n);
    for(int i=0;i<4;i++){for(int x=0;x<n;x++)for(int z=0;z<n;z++){az(d+1);for(int j=0;j<4;j++)am(H[i][j],da[j][x][z],d+1);ar(fl[i][x][z],d+1);}M t=cov(fl[i],i,d);for(int x=0;x<n;x++)for(int z=0;z<n;z++)rhs[x][z]=add(rhs[x][z],t[x][z]);}
    for(int x=0;x<n;x++)for(int z=0;z<n;z++)rhs[x][z]=add(rhs[x][z],mul(Vp,a[x][z],d));
    a=solve(rhs,m,d);u64 t=0;for(int i=0;i<n;i++)t=ad(t,a[i][i][0]);printf(" %llu",(unsigned long long)t);}
  }
  printf("\n");fflush(stdout);pt++;}
}
