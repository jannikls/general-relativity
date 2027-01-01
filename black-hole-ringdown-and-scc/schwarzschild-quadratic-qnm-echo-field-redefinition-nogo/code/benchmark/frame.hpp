// file: frame.hpp
// sparse evaluation in the null frame e=(l,n,m,mb), eta01=1, eta23=-1. Rotation coefficients from commutators.
#pragma once
#include "geom.hpp"
struct Fr{ const Bg&B; int N; J g[4][4][4]; // nabla_{e_a} e_b = g[c][a][b] e_c
  static int up(int a){return a^1;} static int sg(int a){return a<2?1:-1;}
  const V4& e(int a)const{ return a==0?B.l:a==1?B.n:a==2?B.m:B.mb; }
  Fr(const Bg&b,int N_):B(b),N(N_){ Har z{Z(0),0}; V4 lo[4]; lo[1]=B.nl;lo[2]=B.ml;lo[3]=B.mbl; for(int p=0;p<4;p++){lo[0][p]=J(B.N);for(int q=0;q<4;q++)lo[0][p]+=B.g[p][q]*B.l[q];}
    J T[4][4][4]; // T[a][b][c]= <e_a,[e_b,e_c]>
    V4 E[4]; for(int a=0;a<4;a++){E[a]=e(a);for(auto&v:E[a])v.n=std::min(v.n,N+1);} for(int b=0;b<4;b++)for(int c=b+1;c<4;c++){ V4 k; for(int p=0;p<4;p++){ k[p]=J(N); for(int q=1;q<3;q++){ if(E[b][q].nz&&E[c][p].nz)k[p]+=E[b][q]*dd(q,E[c][p],z); if(E[c][q].nz&&E[b][p].nz)k[p]=k[p]-E[c][q]*dd(q,E[b][p],z);} } for(int a=0;a<4;a++){J s(N); for(int p=0;p<4;p++)if(k[p].nz&&lo[a][p].nz)s+=lo[a][p]*k[p]; clean(s); T[a][b][c]=s;T[a][c][b]=-s;} }
    for(auto&u:T)for(int b=0;b<4;b++)u[b][b]=J(N); Z hf=Z(1)/Z(2);
    // <nabla_a e_b, e_c> = ( <[a,b],c> - <[b,c],a> + <[c,a],b> )/2
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){ J s=hf*(T[c][a][b]-T[a][b][c]+T[b][c][a]); clean(s); g[up(c)][a][b]=sg(c)>0?s:-s; } }
  static void clean(J&s){ if(!s.nz)return; double m=-1e300; for(int k=0;k<(s.n+1)*(s.n+2)/2;k++)m=std::max(m,lg(s.c[k])); if(m<-(64*LIMBS)*0.62)s=J(s.n); }
  J D(int a,const J&f,const Har&w)const{ return B.dv(e(a),f,w); }
  typedef J T3[4][4][4];
  // metric perturbation in frame components H[a][b]
  struct P{ J h[4][4]; J C[4][4][4]; V4 tr; };
  void first(const J&hll,const J&hlm,const J&hlb,const J&hmm,const J&hbb,const Har&w,P&o)const{ // components h(l,l),h(l,m),h(l,mb),h(m,m),h(mb,mb)
    for(auto&u:o.h)for(auto&v:u)v=J(4); o.h[0][0]=hll;o.h[0][2]=o.h[2][0]=hlm;o.h[0][3]=o.h[3][0]=hlb;o.h[2][2]=hmm;o.h[3][3]=hbb;
    J nb[4][4][4]; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=b;c<4;c++){ J s(3); if(o.h[b][c].nz)s=D(a,o.h[b][c],w); for(int d=0;d<4;d++){ if(g[d][a][b].nz&&o.h[d][c].nz)s=s-g[d][a][b]*o.h[d][c]; if(g[d][a][c].nz&&o.h[b][d].nz)s=s-g[d][a][c]*o.h[b][d]; } s.n=std::min(s.n,3); nb[a][b][c]=s; if(b!=c)nb[a][c][b]=s; }
    Z hf=Z(1)/Z(2); for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=b;c<4;c++){ int d=up(a); J s=nb[b][c][d]+nb[c][b][d]-nb[d][b][c]; s=(sg(a)>0?hf:-hf)*s; o.C[a][b][c]=s; if(b!=c)o.C[a][c][b]=s; }
    for(int b=0;b<4;b++){o.tr[b]=J(3);for(int a=0;a<4;a++)o.tr[b]+=o.C[a][a][b];} }
  // Ric12 on the pairs nn, n mb, mb mb
  void second(const P&A,const P&Bq,const Har&w,J&nn,J&nm,J&mm)const{ static thread_local J X[4][4][4]; bool same=&A==&Bq; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=b;c<4;c++){ J s(3); for(int d=0;d<4;d++){ if(A.h[up(a)][d].nz&&Bq.C[d][b][c].nz)s+=A.h[up(a)][d]*Bq.C[d][b][c]; if(!same&&Bq.h[up(a)][d].nz&&A.C[d][b][c].nz)s+=Bq.h[up(a)][d]*A.C[d][b][c]; } if(same)s=s+s; if(sg(a)>0)s=-s; X[a][b][c]=s; if(b!=c)X[a][c][b]=s; }
    V4 tr; for(int b=0;b<4;b++){tr[b]=J(3);for(int a=0;a<4;a++)tr[b]+=X[a][a][b];}
    auto ric=[&](int b,int c){ J s(2); for(int a=0;a<4;a++){ if(X[a][b][c].nz)s+=D(a,X[a][b][c],w); for(int d=0;d<4;d++){ if(g[a][a][d].nz&&X[d][b][c].nz)s+=g[a][a][d]*X[d][b][c]; if(g[d][a][b].nz&&X[a][d][c].nz)s=s-g[d][a][b]*X[a][d][c]; if(g[d][a][c].nz&&X[a][b][d].nz)s=s-g[d][a][c]*X[a][b][d]; if(same){ if(A.C[a][c][d].nz&&A.C[d][a][b].nz)s=s-Z(2)*(A.C[a][c][d]*A.C[d][a][b]); } else { if(A.C[a][c][d].nz&&Bq.C[d][a][b].nz)s=s-A.C[a][c][d]*Bq.C[d][a][b]; if(Bq.C[a][c][d].nz&&A.C[d][a][b].nz)s=s-Bq.C[a][c][d]*A.C[d][a][b]; } } }
      if(tr[b].nz)s=s-D(c,tr[b],w); for(int d=0;d<4;d++){ if(g[d][c][b].nz&&tr[d].nz)s+=g[d][c][b]*tr[d]; if(A.tr[d].nz&&Bq.C[d][b][c].nz)s+=A.tr[d]*Bq.C[d][b][c]; if(Bq.tr[d].nz&&A.C[d][b][c].nz)s+=Bq.tr[d]*A.C[d][b][c]; } s.n=std::min(s.n,2); return s; };
    nn=ric(1,1); nm=ric(1,3); mm=ric(3,3); }
};
