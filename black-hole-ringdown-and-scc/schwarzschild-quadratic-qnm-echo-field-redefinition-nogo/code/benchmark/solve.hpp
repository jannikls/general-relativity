// file: solve.hpp
// angular eigenpairs, multidomain radial collocation on a complex contour in zeta=1/(r-r_-)
#pragma once
#include "geom.hpp"
#include "ode.hpp"
#include <algorithm>
#include <thread>
#include <atomic>
typedef std::vector<Z> VZ; typedef std::vector<VZ> MZ;
// solve A X = B in place, partial pivoting. returns log2|pivot| min-ish
inline void lus(MZ&A,MZ&B){ int n=A.size(),m=B[0].size(); for(int i=0;i<n;i++){ double b=-1e300; for(auto&v:A[i])b=std::max(b,lg(v)); Z sc=Z(1); { arf_t t; arf_init(t); arf_one(t); arf_mul_2exp_si(t,t,-(slong)b); nfloat_set_arf(sc.d,t,CR()); arf_clear(t);} for(auto&v:A[i])v*=sc; for(auto&v:B[i])v*=sc; }
  for(int k=0;k<n;k++){ int p=k; double b=-1e300; for(int i=k;i<n;i++){double v=lg(A[i][k]); if(v>b){b=v;p=i;}} std::swap(A[k],A[p]);std::swap(B[k],B[p]); Z iv=Z(1)/A[k][k]; for(int i=k+1;i<n;i++){ if(A[i][k].zero())continue; Z f=-(A[i][k]*iv); for(int j=k+1;j<n;j++)A[i][j]+=f*A[k][j]; for(int j=0;j<m;j++)B[i][j]+=f*B[k][j]; } A[k][k]=iv; }
  for(int k=n-1;k>=0;k--)for(int j=0;j<m;j++){ Z s=B[k][j]; for(int i=k+1;i<n;i++)s-=A[k][i]*B[i][j]; B[k][j]=s*A[k][k]; } }
struct Ang{ int m,l,L; Z E; VZ v; }; // S=sum v_j Y_{lm0+j}, sum v^2=1, v[l-l0]>0-ish
inline int l0(int m){return std::max(2,std::abs(m));}
inline Z xdiag(int l,int m){return Z(2*m)/Z(l*(l+1));}
inline Z xoff(int l,int m){return zsqrt(Z((l*l-m*m)*(l*l-4))/(Z(l*l)*Z(4*l*l-1)));} // <l-1|x|l>
inline MZ angmat(int m,const Z&c,int n){ int b=l0(m); int N=n+2; MZ X(N,VZ(N)); for(int j=0;j<N;j++){X[j][j]=xdiag(b+j,m); if(j)X[j-1][j]=X[j][j-1]=xoff(b+j,m);} MZ A(n,VZ(n)); for(int i=0;i<n;i++)for(int j=std::max(0,i-2);j<std::min(n,i+3);j++){Z q; for(int k=std::max(0,std::max(i,j)-1);k<=std::min(i,j)+1&&k<N;k++)q+=X[i][k]*X[k][j]; A[i][j]=-(Z(4)*c*X[i][j])-c*c*q; if(i==j)A[i][j]+=Z((b+i)*(b+i+1)-2);} return A;}
inline void rqi(const MZ&A,VZ&v,Z&E,int its){ int n=v.size(); for(int t=0;t<its;t++){ Z num,den; for(int i=0;i<n;i++){den+=v[i]*v[i]; for(int j=std::max(0,i-2);j<std::min(n,i+3);j++)num+=v[i]*A[i][j]*v[j];} E=num/den; MZ M=A,B(n,VZ(1)); for(int i=0;i<n;i++){M[i][i]=M[i][i]-E;B[i][0]=v[i];} // tiny shift keeps the solve finite
    { arf_t e; arf_init(e); arf_one(e); arf_mul_2exp_si(e,e,-(64*LIMBS-24)); Z s; nfloat_set_arf(s.d,e,CR()); arf_clear(e); for(int i=0;i<n;i++)M[i][i]+=s; }
    lus(M,B); Z q; for(int i=0;i<n;i++)q+=B[i][0]*B[i][0]; q=Z(1)/zsqrt(q); for(int i=0;i<n;i++)v[i]=B[i][0]*q; } Z num,den; for(int i=0;i<n;i++){den+=v[i]*v[i]; for(int j=std::max(0,i-2);j<std::min(n,i+3);j++)num+=v[i]*A[i][j]*v[j];} E=num/den; }
inline Ang angular(int l,int m,const Z&c,int n){ Ang o; o.m=m;o.l=l;o.L=n; o.v.assign(n,Z()); o.v[l-l0(m)]=Z(1); int st=std::max(1,(int)std::ceil(2*std::abs(D(c)))); for(int k=1;k<=st;k++){ MZ A=angmat(m,c*Z(k)/Z(st),n); rqi(A,o.v,o.E,k==st?6:2);} int p=l-l0(m); if(D(o.v[p]).real()<0)for(auto&u:o.v)u=-u; return o; }
inline void angrefine(Ang&o,const Z&c){ MZ A=angmat(o.m,c,o.L); rqi(A,o.v,o.E,4); if(D(o.v[o.l-l0(o.m)]).real()<0)for(auto&u:o.v)u=-u; }
// spherical values and x-derivatives at x (unit sphere norm, positive leading sign)
inline void sph(int m,int n,const Z&x,VZ&y,VZ&yp){ int b=l0(m); y.assign(n,Z());yp.assign(n,Z()); // m>=2: (1+x)^{(m+2)/2}(1-x)^{(m-2)/2}
  Z num=Z(2*m+1),den=Z(4)*zpi(); for(int k=1;k<=2*m;k++)num*=Z(k); for(int k=1;k<=m-2;k++)den*=Z(k); for(int k=1;k<=m+2;k++)den*=Z(k); Z c=zsqrt(num/den); for(int k=0;k<m;k++)c=c/Z(2); Z u=Z(1)+x,w=Z(1)-x; Z f=c; if(m%2)f*=zsqrt(u*w); for(int k=0;k<(m+2)/2;k++)f*=u; for(int k=0;k<(m-2)/2;k++)f*=w; y[0]=f; yp[0]=f*(Z(m+2)/(Z(2)*u)-Z(m-2)/(Z(2)*w)); for(int j=0;j+1<n;j++){ Z o=Z(1)/xoff(b+j+1,m),d=x-xdiag(b+j,m); y[j+1]=d*y[j]; yp[j+1]=y[j]+d*yp[j]; if(j){Z q=xoff(b+j,m); y[j+1]-=q*y[j-1]; yp[j+1]-=q*yp[j-1];} y[j+1]*=o; yp[j+1]*=o; } }
struct Kerr{ Z a,b,rp,rm; Kerr(const Z&eps){ b=eps; a=zsqrt(Z(1)-b*b); rp=Z(1)+b; rm=Z(1)-b; } };
struct Cheb{ int N; VZ s[3]; MZ T[3],T1[3],T2[3]; VZ d1p,d1m; // k=0: N-2 nodes, k=1: N-1 nodes
  Cheb(int N_):N(N_){ for(int k=0;k<2;k++){int M=N-2+k; for(int j=0;j<M;j++){Z x=zcospi(2*j+1,2*M); s[k].push_back(x); VZ a(N),b(N),c(N); a[0]=Z(1);a[1]=x;b[1]=Z(1); for(int i=2;i<N;i++){a[i]=Z(2)*x*a[i-1]-a[i-2]; b[i]=Z(2)*a[i-1]+Z(2)*x*b[i-1]-b[i-2]; c[i]=Z(4)*b[i-1]+Z(2)*x*c[i-1]-c[i-2];} T[k].push_back(a);T1[k].push_back(b);T2[k].push_back(c);} } for(int i=0;i<N;i++){d1p.push_back(Z(i*i)); d1m.push_back(Z(i%2? i*i:-i*i));} } };
struct Path{ VZ z; std::vector<const Cheb*> C; int K()const{return z.size()-1;} };
// near real axis from the horizon to zeta=zr, then rotate r into the upper half plane
inline Path mkpath(const Kerr&k,double q0,double q,double zr,double z2,double ph){ Path p; Z zh=Z(1)/(Z(2)*k.b); p.z.push_back(zh); double L0=lg(zh)-std::log2(zr); double lz=std::log2(zr); if(L0>std::log2(q0)*1.2){ Z v=zh*(Z(1)/Z(q0)); p.z.push_back(v); L0-=std::log2(q0); } double e=L0/std::log2(q); int n=std::max(1,(int)std::ceil(e)); if(L0>0.05){ Z Zr(zr); 
      // geometric ratios: exact values are irrelevant, use doubles for the exponents
      for(int i=n-1;i>=1;i--){ double lv=lz+i*L0/n; double fl=std::floor(lv); arf_t t; arf_init(t); arf_set_d(t,std::exp2(lv-fl)); arf_mul_2exp_si(t,t,(slong)fl); Z v; nfloat_set_arf(v.d,t,CR()); arf_clear(t); p.z.push_back(v);} p.z.push_back(Zr);} 
  double zz=std::min(zr,D(zh).real()); cd A=zz,B=std::polar(z2,-ph); p.z.push_back(Z(0.5*(A+B)*std::polar(1.0,0.0))); p.z.push_back(Z(B)); p.z.push_back(Z(0)); return p; }
struct Rad{ int s,m; Z w,E; };
struct Coef{ Z A2,A1,A0,r,g,rest; }; // operator on Y as function of zeta
inline Coef coef(const Kerr&k,const Rad&q,const Z&ze){ Coef o; Z i=I_(); Z iz=Z(1)/ze,r=k.rm+iz; o.r=r; Z De=(r-k.rp)*(r-k.rm),Dp=Z(2)*(r-Z(1)); Z W=i*q.w, P=i*(Z(2)*k.rp*q.w-k.a*Z(q.m))/(Z(2)*k.b); Z e=Z(2)*W-Z(1),iD=Z(1)/De; Z g=W+e*ze-Z(2)*k.b*P*iD-Z(q.s)*Dp*iD; Z gp=-(e*ze*ze)+Z(2)*k.b*P*Dp*iD*iD-Z(q.s)*(Z(2)*iD-Dp*Dp*iD*iD); Z K=(r*r+k.a*k.a)*q.w-k.a*Z(q.m); Z V=(K*K-Z(2*q.s)*i*(r-Z(1))*K)*iD+Z(4*q.s)*i*q.w*r-(q.E+k.a*k.a*q.w*q.w-Z(2*q.m)*k.a*q.w); o.g=g; o.A0=De*(gp+g*g)+Z(q.s+1)*Dp*g+V; Z z2=ze*ze; o.A2=De*z2*z2; o.A1=Z(2)*De*z2*ze-z2*(Z(2)*g*De+Z(q.s+1)*Dp); return o; }
struct Dom{ Z mid,hf; int k; MZ sol; }; // sol[coef][rhs]
struct Radial{ const Kerr&K; const Path&P; Rad q; int ND; std::vector<Dom> dom; std::vector<VZ> Yc; // chebyshev coefficients per domain
  Radial(const Kerr&k,const Path&p,const Rad&q_):K(k),P(p),q(q_),ND(p.K()){}
  Z node(int d,int j)const{ bool e=(d==0||d==ND-1); Z mid=(P.z[d]+P.z[d+1])/Z(2),hf=(P.z[d+1]-P.z[d])/Z(2); return mid+hf*P.C[d]->s[e][j]; }
  int nn(int d)const{return P.C[d]->N-2+(d==0||d==ND-1);} 
  void domains(const std::vector<VZ>*src){ dom.resize(ND); std::vector<Thr> th; for(int d=0;d<ND;d++)th.emplace_back([&,d]{ const Cheb&C=*P.C[d]; int N=C.N; bool e=(d==0||d==ND-1); int M=N-2+e; Dom&o=dom[d]; o.k=e; o.mid=(P.z[d]+P.z[d+1])/Z(2);o.hf=(P.z[d+1]-P.z[d])/Z(2); Z i1=Z(1)/o.hf,i2=i1*i1; MZ A(N,VZ(N)); int nr=3; MZ B(N,VZ(nr)); for(int j=0;j<M;j++){Coef c=coef(K,q,o.mid+o.hf*C.s[e][j]); Z u=c.A2*i2,v=c.A1*i1; for(int i=0;i<N;i++)A[j][i]=u*C.T2[e][j][i]+v*C.T1[e][j][i]+c.A0*C.T[e][j][i]; if(src)B[j][2]=(*src)[d][j]; }
      int row=M; if(d>0){for(int i=0;i<N;i++)A[row][i]=Z(i%2?-1:1); B[row][0]=Z(1); row++;} if(d<ND-1){for(int i=0;i<N;i++)A[row][i]=Z(1); B[row][1]=Z(1); row++;} lus(A,B); o.sol=B; }); for(auto&t:th)t.join(); }
  Z der(int d,int side,int rhs)const{ const Cheb&C=*P.C[d]; Z s; const VZ&w=side>0?C.d1p:C.d1m; for(int i=0;i<C.N;i++)s+=w[i]*dom[d].sol[i][rhs]; return s/dom[d].hf; }
  // homogeneous: normalise value 1 at interface J, return derivative mismatch there
  Z hom(int J){ domains(nullptr); int n=ND-1; VZ u(n); u[J]=Z(1); // interfaces 0..n-1 between d and d+1
    // left sweep: u_{i}=t_i u_{i+1}
    VZ t(n),s(n); for(int i=0;i<J;i++){ // der(i,+): left value*der0+ right*der1 ; der(i+1,-)
      Z A=der(i,1,1)-der(i+1,-1,0); if(i>0)A+=der(i,1,0)*t[i-1]; t[i]=der(i+1,-1,1)/A; }
    for(int i=n-1;i>J;i--){ Z A=der(i,1,1)-der(i+1,-1,0); if(i<n-1)A-=der(i+1,-1,1)*s[i+1]; s[i]=-(der(i,1,0)/A);} 
    for(int i=J-1;i>=0;i--)u[i]=t[i]*u[i+1]; for(int i=J+1;i<n;i++)u[i]=s[i]*u[i-1];
    Z F=der(J,1,1)-der(J+1,-1,0); if(J>0)F+=der(J,1,0)*u[J-1]; if(J<n-1)F-=der(J+1,-1,1)*u[J+1]; assemble(u,false); return F*(P.z[J+1]); }
  void assemble(const VZ&u,bool part){ Yc.resize(ND); for(int d=0;d<ND;d++)Yc[d].assign(P.C[d]->N,Z()); for(int d=0;d<ND;d++)for(int i=0;i<P.C[d]->N;i++){Z s; if(d>0)s+=dom[d].sol[i][0]*u[d-1]; if(d<ND-1)s+=dom[d].sol[i][1]*u[d]; if(part)s+=dom[d].sol[i][2]; Yc[d][i]=s;} }
  void inhom(const std::vector<VZ>&src){ domains(&src); int n=ND-1; MZ A(n,VZ(n)),B(n,VZ(1)); for(int i=0;i<n;i++){ if(i>0)A[i][i-1]=der(i,1,0); A[i][i]=der(i,1,1)-der(i+1,-1,0); if(i<n-1)A[i][i+1]=-der(i+1,-1,1); B[i][0]=der(i+1,-1,2)-der(i,1,2);} lus(A,B); VZ u(n); for(int i=0;i<n;i++)u[i]=B[i][0]; assemble(u,true); }
  Z inf()const{ Z s; for(auto&v:Yc[ND-1])s+=v; return s; }
  double tail()const{ double w=-1e300; for(int d=0;d<ND;d++){double M=-1e300; for(auto&v:Yc[d])M=std::max(M,lg(v)); int N=Yc[d].size(); w=std::max(w,std::max(lg(Yc[d][N-1]),lg(Yc[d][N-2]))-M);} return w*0.30103; }
  std::string tails()const{ std::string o; char b[40]; for(int d=0;d<ND;d++){double M=-1e300; for(auto&v:Yc[d])M=std::max(M,lg(v)); snprintf(b,40," %.1f",0.30103*(std::max(lg(Yc[d][Yc[d].size()-1]),lg(Yc[d][Yc[d].size()-2]))-M)); o+=b;} return o; }
  void val(int d,int j,Z&y,Z&yz)const{ const Cheb&C=*P.C[d]; bool e=dom[d].k; y=Z();yz=Z(); for(int i=0;i<C.N;i++){y+=Yc[d][i]*C.T[e][j][i]; yz+=Yc[d][i]*C.T1[e][j][i];} yz=yz/dom[d].hf; }
};
struct Mode{ int l,m; Z w; Ang S; std::shared_ptr<Radial> R; };
