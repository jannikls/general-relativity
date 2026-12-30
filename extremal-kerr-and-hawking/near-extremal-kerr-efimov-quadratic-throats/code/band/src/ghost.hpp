#pragma once
#include <algorithm>
#include "thermal.hpp"
namespace ghost {
// Second order Taylor coefficients in spin or in h-1/2.
struct J{
 R a,d,c;
 J(long v=0):a(v){}
 J(R x,R y=0,R z=0):a(x),d(y),c(z){}
 friend J operator+(J f,J g){return {f.a+g.a,f.d+g.d,f.c+g.c};}
 friend J operator-(J f,J g){return {f.a-g.a,f.d-g.d,f.c-g.c};}
 friend J operator-(J f){return {-f.a,-f.d,-f.c};}
 friend J operator*(J f,J g){return {f.a*g.a,f.a*g.d+f.d*g.a,f.a*g.c+f.d*g.d+f.c*g.a};}
 friend J operator/(J f,J g){
  R w=f.a/g.a,v=(f.d-w*g.d)/g.a;
  return {w,v,(f.c-w*g.c-v*g.d)/g.a};
 }
};
struct Mon {int index,x,s,m,c;};
const Mon coeff[]={
#include "ghost.inc"
};
using Vec=array<J,4>;
using Mat=array<Vec,4>;
J det(Mat A){
 J d=0;
 array<int,4> p{0,1,2,3};
 do{
   J a=1;
   for(int i=0;i<4;i++){
    a=a*A[i][p[i]];
    for(int k=0;k<i;k++)if(p[k]>p[i])a=-a;
   }
   d=d+a;
 }while(next_permutation(p.begin(),p.end()));
 return d;
}
int binom(int n,int k){int a=1;for(int j=1;j<=k;j++)a=a*(n+1-j)/j;return a;}
// Four analytic columns at t=1-x=0. Solve the two reflection problems at t=1.
array<J,2> shoot(R s,int m,int N,bool tangent,bool weight=false){
 J S(s,tangent?R(1):R(0)),z=S*S,R0=1+z,h=z/R0;
 J sp[9];sp[0]=1;for(int j=1;j<=8;j++)sp[j]=sp[j-1]*S;
 Mat P[7]{},M[2]{};
 for(auto q:coeff){
  J v=sp[q.s]*(q.c*(q.m==2?m*m:q.m==1?m:1))/(4*R0*R0*R0*R0);
  for(int j=0;j<=q.x;j++){
   J &r=P[j][q.index/4][q.index%4];
   r=r+v*(binom(q.x,j)*(j%2?-1:1));
  }
 }
 if(weight){
   // h=1/2+zeta adds zeta^2 I - 2 zeta w_1 to the frame equation.
   R z2=sq(s),G[3]={1,0,z2};
   auto add=[&](int i,int j,int k,R v,bool second=false){
     for(int l=0;l<=k;l++){
       R b=v*(binom(k,l)*(l%2?-1:1))/sq(1+z2);
       J &p=P[l][i][j];p=p+(second?J(0,0,b):J(0,b,0));
     }
   };
   for(int k:{0,2}){
     R r=s*G[k],t=s*r;
     add(0,2,k+1,2*r);add(0,2,k,-2*r);
     add(0,3,k+1,2*r);add(0,3,k,2*r);
     add(1,2,k+2,2*t);add(1,2,k+1,-2*t);
     add(1,3,k+2,-2*t);add(1,3,k+1,-2*t);
     add(2,0,k+1,-r);add(2,0,k,-r);
     add(2,1,k+2,t);add(2,1,k+1,t);
     add(3,0,k,r);add(3,0,k+1,-r);
     add(3,1,k+1,t);add(3,1,k+2,-t);
     for(int l:{0,2})for(int i=0;i<4;i++)add(i,i,k+l,G[k]*G[l],true);
   }
 }
 // The scaled Taylor norm is submultiplicative.
 R scale=rat(1,128),rho=rat(3,2);
 auto norm=[&](J a){return ab(a.a)+scale*ab(a.d)+sq(scale)*ab(a.c);};
 R L=0,power=1;
 for(const auto&A:P){
   for(auto &row:A)for(auto &a:row)L=L+norm(a)*power;
   power=power*rho;
 }
 R g=norm(h)*(2*rho+sq(rho));
 check(g<1,"ghost rational inverse");
 R H=1+(L+1)/sq(1-g);
 check(rho*((1+rat(2*m+1,N))/2+H/(2*N*N))<1,"ghost majorant");
 int spin[4]={0,0,1,-1};
 for(int col=0;col<4;col++){
   vector<Vec> f(N+1),q(N),r(N);
   f[0][col]=1;
   Vec F{},D{};
   for(int n=0;n<N;n++)for(int i=0;i<4;i++){
     F[i]=F[i]+f[n][i];D[i]=D[i]+n*f[n][i];
     J v=0;
     for(int k=0;k<=min(n,6);k++)for(int j=0;j<4;j++)v=v+P[k][i][j]*f[n-k][j];
     q[n][i]=v+h*((n?2*q[n-1][i]:J())-(n>1?q[n-2][i]:J()));
     r[n][i]=q[n][i]+h*((n?2*r[n-1][i]:J())-(n>1?r[n-2][i]:J()));
     f[n+1][i]=(n*(n+2*m+1)*f[n][i]-r[n][i])/(2*(n+1)*(n+1+m+spin[i]));
   }
   // Seed at N with a common constant. q and r may be as large as H times it.
   R err=0;
   for(int n=N-6;n<=N;n++)for(int i=0;i<4;i++){
     err=err+norm(f[n][i]);
     if(n<N)err=err+(norm(q[n][i])+norm(r[n][i]))/(1+L);
   }
   // q bound is C (1+L)/(1-g), r bound is C H.
   auto wide=[&](J a,R e){return J(pad(a.a,e),pad(a.d,e/scale),pad(a.c,e/sq(scale)));};
   for(int i=0;i<4;i++){F[i]=wide(F[i],3*err);D[i]=wide(D[i],(3*N+6)*err);}
   for(int k=0;k<2;k++){
     M[k][0][col]=k?F[0]:D[0];M[k][1][col]=k?F[1]:D[1];
     M[k][2][col]=F[2]+(k?-F[3]:F[3]);
     M[k][3][col]=D[2]+(k?D[3]:-D[3]);
   }
 }
 return {det(M[0]),det(M[1])};
}
int ghostCover(R a,R b,int depth){
 R x=mid((a+b)/2);
 auto y=shoot(hull(a,b),1,54,true);
 if(y[1].a.pos() && (y[0].a.neg()||y[0].d.pos()))return 1;
 check(depth<16,"ghost coverage "+x.str());
 return ghostCover(a,x,depth+1)+ghostCover(x,b,depth+1);
}
bool dominance(R s,R x){
 // Row dominance at m=2+q, coefficient by coefficient in q.
 R xp[7],sp[9],W[3][16];xp[0]=sp[0]=1;
 for(int k=1;k<=6;k++)xp[k]=xp[k-1]*x;
 for(int k=1;k<=8;k++)sp[k]=sp[k-1]*s;
 for(auto t:coeff)for(int j=0;j<=t.m;j++){
  R &v=W[j][t.index];v=v+sp[t.s]*xp[t.x]*(t.c*binom(t.m,j)*(1<<(t.m-j)));
 }
 for(auto &A:W)for(int i=0;i<4;i++){
   R v=A[5*i];
   for(int j=0;j<4;j++)if(j!=i)v=v+ab(A[4*i+j]);
   if(!v.neg())return false;
 }
 return true;
}
void run(){
 for(int i=0;i<32;i++)for(int j=0;j<32;j++)
  check(dominance(hull(rat(i,128),rat(i+1,128)),hull(rat(j-16,16),rat(j-15,16))),"ghost dominance");
 auto lo=R("0.2421809544"),hi=R("0.2421809546");
 auto l=shoot(lo,1,112,false),r=shoot(hi,1,112,false);
 check(l[0].a.neg()&&r[0].a.pos(),"ghost crossing");
 auto pair=shoot(hull(lo,hi),1,112,false,true)[0];
 check(arb_contains_zero(pair.d.v)&&pair.c.pos(),"ghost bifurcation");
 cout<<"GHOST_H2 "<<pair.c<<endl;
 int n=ghostCover(0,hi,0);
 cout<<"GHOST_BF (0.2421809544,0.2421809546) boxes "<<n<<endl;
 auto y=shoot(hull(R("0.3601953365530062609"),R("0.3601953365530062610")),2,175,false);
 check(y[0].a.neg()&&y[1].a.pos(),"physical ghost exclusion");
 cout<<"GHOST_AT_PHYSICAL "<<y[0].a<<" "<<y[1].a<<endl;
}
}
