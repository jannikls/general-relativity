// file: geom.hpp
// Kerr in (t,r,x=cos th,phi), signature +---, Kinnersley tetrad, brute-force bilinear Ricci
#pragma once
#include "num.hpp"
#include <array>
typedef std::array<J,4> V4; typedef std::array<std::array<J,4>,4> M4; typedef std::array<M4,4> G3; // G3[a][b][c]
struct Har{ Z w; int m; }; // e^{-i w t + i m phi}
inline J dd(int a,const J&f,const Har&h){ if(a==1)return dr(f); if(a==2)return dx(f); J g=(a==0? (Z(0)-I_()*h.w):(I_()*Z(h.m)))*f; if(g.n==f.n)g.n=f.n-1; return g; }
struct Bg{ static const int NG=5; int N; Z a; J r,x,s,Sig,Del,rho,rhb; // rho=-1/(r-iax), rhb=-1/(r+iax)
  V4 l,n,m,mb,nl,ml,mbl; M4 g,G; G3 Gam; // Gam[a][b][c]
  J al,alb,be,beb,ga,gab,mu,mub,pi,pib,ta,tab,divn,divm,divmb;
  Bg(const Z&a_,const Z&r0,const Z&x0,int N_,bool con_=true):N(N_),a(a_){
    Z i=I_(); r=J::cst(r0,N); r.nz=true; r.c[ix(1,0)]=Z(1); x=J::cst(x0,N); x.nz=true; x.c[ix(0,1)]=Z(1);
    J one=J::cst(Z(1),N); J s2=one-x*x; s=jsqrt(s2); J a2=J::cst(a*a,N); Sig=r*r+a2*x*x; Del=r*r-Z(2)*r+a2;
    J ra=r*r+a2, iD=inv(Del), iS=inv(Sig), is=inv(s);
    J um=r-(i*a)*x, up=r+(i*a)*x; rho=-inv(um); rhb=-inv(up); Z q2=Z(1)/zsqrt(Z(2));
    J zero(N);
    l={ra*iD,one,zero,a*iD}; J h=Z(1)/Z(2)*iS; n={ra*h,-(Del*h),zero,a*h};
    J f=q2*inv(up), fb=q2*inv(um); m={(i*a)*(s*f),zero,-(s*f),i*(is*f)}; mb={(Z(0)-i*a)*(s*fb),zero,-(s*fb),(Z(0)-i)*(is*fb)};
    for(int p=0;p<4;p++)for(int q=0;q<4;q++)g[p][q]=zero; 
    g[0][0]=one-Z(2)*(r*iS); g[0][3]=g[3][0]=(Z(2)*a)*(r*s2*iS); g[1][1]=-(Sig*iD); g[2][2]=-(Sig*inv(s2)); g[3][3]=-(s2*(ra+(Z(2)*a*a)*(r*s2*iS)));
    for(int p=0;p<4;p++)for(int q=0;q<4;q++)G[p][q]=l[p]*n[q]+n[p]*l[q]-m[p]*mb[q]-mb[p]*m[q];
    auto low=[&](const V4&v){V4 o; for(int p=0;p<4;p++){o[p]=J(N); for(int q=0;q<4;q++)o[p]+=g[p][q]*v[q];} return o;};
    nl=low(n); ml=low(m); mbl=low(mb);
    J cot=x*is; be=(Z(0)-Z(1)/(Z(2)*zsqrt(Z(2))))*(rhb*cot); beb=(Z(0)-Z(1)/(Z(2)*zsqrt(Z(2))))*(rho*cot);
    pi=(i*a*q2)*(rho*rho*s); pib=(Z(0)-i*a*q2)*(rhb*rhb*s); ta=(Z(0)-i*a*q2)*(rho*rhb*s); tab=(i*a*q2)*(rho*rhb*s);
    J hf=J::cst(Z(1)/Z(2),N); mu=hf*rho*rho*rhb*Del; mub=hf*rhb*rhb*rho*Del; J gg=hf*rho*rhb*(r-one); ga=mu+gg; gab=mub+gg; al=pi-beb; alb=pib-be;
    auto dv=[&](const V4&v){ return (dr(Sig*v[1])+dx(Sig*v[2]))*iS; }; divn=dv(n); divm=dv(m); divmb=dv(mb);
    if(!con_)return; Har z0; z0.w=Z(0); z0.m=0; conn(trunc(g,std::min(N,NG)),z0,Gam0L); raise(trunc(G,Gam0L[0][0][0].n),Gam0L,Gam);
  }
  G3 Gam0L;
  // lower connection L[d][b][c]=(d_b h_cd + d_c h_bd - d_d h_bc)/2
  static void conn(const M4&h,const Har&w,G3&L){ static thread_local G3 dh; for(int k=0;k<4;k++)for(int p=0;p<4;p++)for(int q=p;q<4;q++){dh[k][p][q]=dd(k,h[p][q],w); if(p!=q)dh[k][q][p]=dh[k][p][q];}
    Z hf=Z(1)/Z(2); for(int d=0;d<4;d++)for(int b=0;b<4;b++)for(int c=b;c<4;c++){L[d][b][c]=hf*(dh[b][c][d]+dh[c][b][d]-dh[d][b][c]); if(b!=c)L[d][c][b]=L[d][b][c];}}
  static void raise(const M4&G,const G3&L,G3&O,bool add=false){ int n=L[0][0][0].n; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=b;c<4;c++){ J s(n); for(int d=0;d<4;d++)s+=G[a][d]*L[d][b][c]; if(add)s=s+O[a][b][c]; O[a][b][c]=s; if(b!=c)O[a][c][b]=s; }}
  static M4 mm(const M4&A,const M4&B){M4 C; for(int i=0;i<4;i++)for(int j=0;j<4;j++){J s(std::min(A[0][0].n,B[0][0].n)); for(int k=0;k<4;k++)s+=A[i][k]*B[k][j]; C[i][j]=s;} return C;}
  static M4 trunc(const M4&A,int n){M4 B=A; for(auto&u:B)for(auto&v:u)v.n=std::min(v.n,n); return B;}
  // d_a X^a_bc - d_c X^a_ba
  static void divpart(const G3&X,const Har&w,M4&R){ int n=X[0][0][0].n-1; V4 tr; for(int b=0;b<4;b++){tr[b]=J(n+1); for(int a=0;a<4;a++)tr[b]+=X[a][b][a];}
    for(int b=0;b<4;b++)for(int c=b;c<4;c++){J s(n); for(int a=0;a<4;a++)s+=dd(a,X[a][b][c],w); s=s-dd(c,tr[b],w); R[b][c]=s;} }
  // G^a_ad H^d_bc - G^a_cd H^d_ab (added)
  static void quad(const G3&A,const G3&B,M4&R){ int n=std::min(A[0][0][0].n,B[0][0][0].n); n=std::min(n,R[0][0].n); V4 tr; for(int d=0;d<4;d++){tr[d]=J(n);for(int a=0;a<4;a++)tr[d]+=A[a][a][d];}
    for(int b=0;b<4;b++)for(int c=b;c<4;c++){J s(n); for(int d=0;d<4;d++){s+=tr[d]*B[d][b][c]; for(int a=0;a<4;a++)s=s-A[a][c][d]*B[d][a][b];} R[b][c]=R[b][c]+s;}}
  static void sym(M4&R){for(int b=0;b<4;b++)for(int c=0;c<b;c++)R[b][c]=R[c][b];}
  struct Lin{ M4 G1; G3 L,Gm; };
  Lin lin(const M4&h,const Har&w)const{ Lin o; conn(h,w,o.L); int n=o.L[0][0][0].n; M4 T=mm(trunc(G,n),h); T=mm(T,trunc(G,n)); for(auto&u:T)for(auto&v:u)v=-v; o.G1=T; raise(G,o.L,o.Gm); raise(T,Gam0L,o.Gm,true); return o;}
  M4 ric1(const Lin&A,const Har&w)const{ M4 R; for(auto&u:R)for(auto&v:u)v=J(A.L[0][0][0].n-1); divpart(A.Gm,w,R); quad(Gam,A.Gm,R); quad(A.Gm,Gam,R); sym(R); return R;}
  // lambda1 lambda2 coefficient of Ric(g+l1 h1+l2 h2)
  M4 ric12(const Lin&A,const M4&h1,const Lin&B,const M4&h2,const Har&w)const{ int n=A.L[0][0][0].n; M4 T1=mm(A.G1,h2),T2=mm(B.G1,h1); M4 Gt=trunc(G,n); T1=mm(T1,Gt);T2=mm(T2,Gt); M4 G12; for(int i=0;i<4;i++)for(int j=0;j<4;j++)G12[i][j]=-(T1[i][j]+T2[i][j]);
    G3 X; raise(G12,Gam0L,X); raise(A.G1,B.L,X,true); raise(B.G1,A.L,X,true);
    M4 R; for(auto&u:R)for(auto&v:u)v=J(n-1); divpart(X,w,R); quad(Gam,X,R); quad(X,Gam,R); quad(A.Gm,B.Gm,R); quad(B.Gm,A.Gm,R); sym(R); return R;}
  J dv(const V4&v,const J&f,const Har&w)const{ J s(f.n-1); for(int a=0;a<4;a++) if(v[a].nz) s+=v[a]*dd(a,f,w); return s;}
  J con(const M4&R,const V4&u,const V4&v)const{ J s(R[0][0].n); for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(u[a].nz&&v[b].nz)s+=u[a]*v[b]*R[a][b]; return s;}
  // Teukolsky's T4 source operator on a symmetric tensor
  J S4(const M4&R,const Har&w)const{ return S4c(con(R,n,n),con(R,n,mb),con(R,mb,mb),w); }
  J S4c(const J&nn,const J&nm,const J&mm_,const Har&w)const{
    J A=dv(mb,nm,w)+(Z(2)*al-Z(2)*tab)*nm-(dv(n,mm_,w)+(Z(2)*ga-Z(2)*gab+mub)*mm_);
    J B=dv(n,nm,w)+(Z(2)*ga+Z(2)*mub)*nm-(dv(mb,nn,w)+(Z(2)*beb+Z(2)*al-tab)*nn);
    return dv(n,A,w)+(Z(3)*ga-gab+Z(4)*mu+mub)*A+dv(mb,B,w)+(beb-tab+Z(3)*al+Z(4)*pi)*B; }
  J O4(const J&P,const Har&w)const{ J A=dv(l,P,w)-rho*P; J B=dv(m,P,w)+(Z(4)*be-ta)*P; return dv(n,A,w)+(Z(3)*ga-gab+Z(4)*mu+mub)*A-(dv(mb,B,w)+(beb-tab+Z(3)*al+Z(4)*pi)*B)-Z(3)*(rho*rho*rho*P); }
  // metric from Hertz potential psi (spin+2 Teukolsky field). cc=false: the adjoint of S4; cc=true: complex-conjugate operators
  void hzc(const J&psi,const Har&w,bool cc,J&hnn,J&hnm,J&hmm)const{
    const V4&M=cc?m:mb; const J&A=cc?alb:al,&Bb=cc?be:beb,&g_=cc?gab:ga,&gb=cc?ga:gab,&u=cc?mub:mu,&ub=cc?mu:mub,&p=cc?pib:pi,&tb=cc?ta:tab,&dm=cc?divm:divmb,&rh=cc?rhb:rho;
    J ir=inv(rh); J P=ir*ir*ir*ir*psi;
    auto adj=[&](const V4&v,const J&dvv,const J&c,const J&f){ return c*f-dvv*f-dv(v,f,w); };
    J A1=adj(n,divn,Z(3)*g_-gb+Z(4)*u+ub,P), A2=adj(M,dm,Bb-tb+Z(3)*A+Z(4)*p,P);
    hnm=adj(M,dm,Z(2)*A-Z(2)*tb,A1)+adj(n,divn,Z(2)*g_+Z(2)*ub,A2);
    hmm=-adj(n,divn,Z(2)*g_-Z(2)*gb+ub,A1); hnn=-adj(M,dm,Z(2)*Bb+Z(2)*A-tb,A2); }
  M4 hertz(const J&psi,const Har&w,bool cc)const{ J hnn,hnm,hmm; hzc(psi,w,cc,hnn,hnm,hmm); const V4&Ml=cc?ml:mbl; M4 h; Z hf=Z(1)/Z(2); for(int a=0;a<4;a++)for(int b=a;b<4;b++){h[a][b]=nl[a]*nl[b]*hnn+Ml[a]*Ml[b]*hmm+hf*((nl[a]*Ml[b]+nl[b]*Ml[a])*hnm); if(a!=b)h[b][a]=h[a][b];} return h;}
};
