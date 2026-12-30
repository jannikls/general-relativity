// IE4/8 only. Monomial Taylor models in t=(omega-center)/width,
// full bivariate residual, no sampled frequencies or numerical quadrature fit.
#include "balls.hpp"
using Poly=std::array<Ball,7>;
Poly operator*(const Poly& a,const Poly& b){
 Poly c; for(int j=0;j<7;j++)for(int i=0;i+j<7;i++)c[i+j]=c[i+j]+a[i]*b[j];return c;
}
struct Strip{
 Ball c,h,d,k;
 Strip(Ball l,Ball u,int dd):c((u+l)/2),h((u-l)/2),d(dd),k(Ball(27)/(32*(32+d))){}
 Ball s(Ball r)const{
  Ball F=1/(2*k), t=r-1, g=(8+d)/3;
  return r+F*log(abs(r-4))+(8-F)*log(t)+(24+2*d+g)/(3*t)+g/(2*sq(t));
 }
};
constexpr int K=19;
using Series=array<Z,K+1>;
struct Wave{
 Series a,b;
 Ball error=0;
 Wave(){a[0]=Z(1);}
 pair<Z,Z> value(const Ball& t)const{
  Z A=a[K],B=b[K];
  for(int j=K-1;j>=0;j--){A=A*t+a[j];B=B*t+b[j];}
  return {widen(A,error),widen(B,error)};
 }
 // Use z in [0,1], D B_z = U A - 2 i omega V B.
 // e=0 ordinary, 1 outer, 2 reciprocal infinity, 3 inner.
 void march(const Strip& g,Ball x,Ball y,int e,int N){
  bool infinity=e==2;
  Ball v=y-x, L=infinity?Ball(0):x, M=infinity?Ball(1):v, S=infinity?Ball(-1):v;
  Poly D,U,V;
  Ball Dmin,Lmin,ratio;
  if(infinity){
   Poly t={y,-1},P=t*t*t*Poly{y,-4};
   D=P*Poly{0,0,1};U=P*Poly{0,-1};V=P*Poly{-y};
   V[1]=V[1]-8*pow(y,4);V[2]=V[2]-g.d*pow(y,3);
   Dmin=pow(y-1,3)*(y-4);Lmin=1;ratio=1;
   Ball u=g.h/g.c;
   a[1]=Z(3*u);a[2]=Z(3*sq(u));a[3]=Z(pow(u,3));
  }else{
   Poly t={x-1,v},r={x,v},P=t*t*t*Poly{x-4,v};
   D=P*r;U=P*Poly{v};V=D*Poly{v};
   Poly extra=r*r*r*Poly{v*(8*x+g.d),8*sq(v)};
   for(int i=0;i<7;i++)V[i]=V[i]+extra[i];
   Lmin=min(x,y);ratio=max(x,y)/Lmin;
   Dmin=Lmin*pow(e==3?v:Lmin-1,3)*(e==1?abs(v):min(abs(x-4),abs(y-4)));
  }
  must(0<Dmin,"radial denominator");
  vector<Series> A(N+1),B(N+1);
  A[0]=a;B[0]=b;
  Ball E=0;
  // Solve the triangular system up to z^N. For larger rows compute every defect.
  for(int n=1;n<=N+7;n++){
   int k=n-(e==0);
   Ball diag=(e==0||e==1)?n*D[e]:Ball(0);
   Z inv;
   if(n<=N)inv=Z(1)/Z(diag,e?2*g.c*V[0]:Ball(0));
   Z prev;
   for(int j=0;j<=K;j++){
    Z res,vb;
    for(int i=max(0,k-N-1);i<=min(6,k);i++){
     int l=k-i;
     if(l<=N){
      add(res,A[l][j],U[i]);
      add(vb,B[l][j],V[i]);
     }
     if(l+1<=N && l+1<n)add(res,B[l+1][j],-(l+1)*D[i]);
    }
    res=res-Z(0,2)*(vb*g.c+prev*g.h);
    if(n<=N){
     B[n][j]=res*inv;
     if(e) add(vb,B[n][j],V[0]);
     if(infinity) A[n][j]=B[n][j]*(Ball(-1)/n);
     else A[n][j]=(B[n-1][j]*S-A[n-1][j]*((n-1)*M))*(1/(n*L));
     a[j]=a[j]+A[n][j];b[j]=b[j]+B[n][j];
    }else E=E+norm1(res)/(k-e+1-(int)infinity);
    prev=vb;
   }
   // t^(K+1) term. At infinity B_1 and B_2 have degree <= 3 exactly.
   if(k>=e+(int)infinity)E=E+2*g.h*norm1(prev)/(k-e+1-(int)infinity);
  }
  E=E/Dmin;
  for(int j=0;j<=K;j++){
   if(!infinity)E=E+norm1(A[N][j]*(N*M)-B[N][j]*S)/((N+1)*Lmin);
   E=E+recenter(a[j])+recenter(b[j]);
  }
  error=up(ratio*(error+E));
  must(error<dec("0.001"),"error e="+to_string(e)+" x="+box(x,6)+" E="+box(error,15)+" c="+box(g.c,12));
 }
};
struct Match{
 Wave left,right;
 Ball m;
 Match(const Strip& g,bool outside):m(outside?6:3){
  left.march(g,4,m,1,55);
  Ball r=outside?mid(26/(g.c-g.h)):mid(1+sqrt((g.c-g.h)*(8+g.d)/150));
  right.march(g,outside?0:1,r,outside?2:3,outside?40:32);
  int n=0;
  while(!arb_equal(r.x,m.x)){
   Ball Q=abs(1+sq(r)*(8*r+g.d)/(pow(r-1,3)*(r-4)));
   Ball bound=min(abs(r-4),r-1)/4;
   Ball h=min(bound,2/((g.c+g.h)*Q));
   Ball end=abs(m-r)<h?m:mid(r+(outside?-h:h));
   must(++n<320,"radial steps");
   right.march(g,r,end,0,36);r=end;
  }
 }
 pair<Z,Z> get(const Ball& t)const{
  auto [a,b]=left.value(t);auto [u,v]=right.value(t);
  return {u*b-v*a,u*bar(a)-v*bar(b)};
 }
};
Ball ir(int d){
 Strip g(dec("1e-12"),dec("1e-12"),d);
 Match i(g,false),o(g,true);
 auto [B,A]=i.get(0);auto [P,Q]=o.get(0);
 Ball N=sq(norm1(B*exp(pi()*g.c/g.k)-P/Q*cis(2*g.c*(g.s(o.m)-g.s(i.m)))*A));
 must(abs(N-16)<dec("0.0001"),"ir");
 return N;
}
void fluxIE(int d){
 Ball k=Strip(1,1,d).k,H=Ball(5)/16,l=mid(k/40000);
 Ball ircost=16*l*(l+k/(2*pi())),total=0,trace=0;
 int strips=0;
 while(l<H){
  Ball u=mid(min(l*5/4,H));Strip g(l,u,d);
  Match I(g,false);
  bool ext=l<4*k;
  vector<Match> out;
  if(ext)out.emplace_back(g,true);
  Ball ph=2*(g.s(6)-g.s(3)),T=0,F=0;
  int cells=4096;
  for(int j=0;j<cells;j++){
   Ball t=(hull(2*j,2*j+2)-cells)/cells, w=g.c+g.h*t,q=exp(-pi()*w/k);
   auto [B,A]=I.get(t);
   Ball B2=sq(norm1(B)),amp;
   must(meets(sq(norm1(A))-B2,1),"unitarity");
   if(ext){
    auto [p,r]=out[0].get(t);
    amp=norm1(B-p/r*cis(ph*w)*A*q);
   }else amp=widen(norm1(B),q*norm1(A));
   F=F+w*sq(amp)/(1-sq(q));
   T=T+sq(w)*log(1+B2);
  }
  total=total+F*((u-l)/cells);trace=trace+T*((u-l)/cells);
  l=u;strips++;
 }
 // Use |B|<=15/8 globally. Independent uniform radial mesh for trace.
 Ball cost=0;
 int n=32768;
 for(int j=0;j<n;j++){
  Ball r=1+3*hull(j,j+1)/n;
  Ball p=pow(r-1,3)*(r-4),q=pow(r,4)+pow(r,3)+(15+d)*sq(r)-13*r+4;
  Ball num=sq(r-1)*(4*r-13)*q-p*(4*pow(r,3)+3*sq(r)+2*(15+d)*r-13);
  cost=cost-p*sq(num/r)/pow(q,5);
 }
 Ball budget=cost*(3*pi()/(8*n)),gap=up(budget-trace);
 must(0<gap,"trace");
 Ball a=2*pi()/k,qt=exp(-a*H);
 Ball uv=2*((sq(Ball(15)/8)/log(1+sq(Ball(15)/8)))*gap/H+16*qt*(1+a*H)/sq(a))/(1-qt);
 Ball ans=(total+hull(0,ircost+uv))/(8*sq(pi()));
 cout<<"FLUX "<<bits<<" "<<d<<" "<<strips<<" "<<box(ans)<<" "<<box(total)<<" "<<box(ircost)<<" "<<box(uv)<<" "<<box(budget)<<" "<<box(trace)<<" "<<box(ir(d),12)<<endl;
 must((d==4?dec("6.6870e-6"):dec("5.0170e-6"))<ans && ans<(d==4?dec("6.7352e-6"):dec("5.0534e-6")),"IE containment");
}
