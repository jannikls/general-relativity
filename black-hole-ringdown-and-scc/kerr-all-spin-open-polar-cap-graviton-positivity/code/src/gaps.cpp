// Negative pivot count for the lower comparison operator. One negative pivot bounds the number below the threshold by one.
#include "kernel.hpp"
#include <cstring>
int count(int k,const A&c,const A&z,int L){int m=k+2,l0=std::max(m,2),N=L-l0+1;A k1=4*c+c*c;{int ln=l0+N;A tail=A(ln)*(ln+1)-2*c*m-4*c-k1-z;if(!(0<tail))return -1;}
  auto al=[&](int l){return sqrt(A(l-m)*(l+m)*A(l-2)*(l+2)/(4*A(l)*l-1))/l;};A a0=0,a1=al(l0),ap=0,b0=A(2*m)/(A(l0)*(l0+1)),bm=0;A d1=1,d2=1,lm=0;int neg=0;if(l0==m||l0==2)a1=0; A ai=a1,aim=0;
  for(int i=0;i<N;i++){int l=l0+i;A an=al(l+1),bi=A(2*m)/(A(l)*(l+1));A x2=bi*bi+ai*ai+an*an,dg=A(l)*(l+1)-2*c*m-4*c*bi+c*c-c*c*x2-z;if(i>=N-2)dg=dg-k1;
    A s1=i?A(-1)*(4*c*ai+c*c*ai*(bi+bm)):A(0),s2=i>1?A(-1)*(c*c*ai*aim):A(0);
    A q2=i>1?A(s2/d2):A(0),q1=i?A((s1-(i>1?A(q2*d2*lm):A(0)))/d1):A(0);A t=dg-(i?A(q1*q1*d1):A(0))-(i>1?A(q2*q2*d2):A(0));
    if(arb_is_negative(t.a))neg++;else if(!arb_is_positive(t.a))return -2;d2=d1;d1=t;lm=q1;aim=ai;ai=an;bm=bi;}
  return neg;}
int main(int argc,char **argv){
 check(argc>=2,"arguments");prec=atoi(argv[1]);check(prec==256||prec==512,"precision");
 int k;long c0,c1;char z[8];int old;double a,b;
 while(scanf("%d %lf %lf %7s %d",&k,&a,&b,z,&old)==5){
 c0=lround(1000*a);c1=lround(1000*b); A c=q(c0,1000),v=3*k-q(14,5)*c;
 int L=(int)(1.46*c0/1e3+k+25),n=count(k,c,v,L);
 if(n<0){L*=2;n=count(k,c,v,L);}
 printf("%d %ld %ld %d %d\n",k,c0,c1,n,L);
 }
}
