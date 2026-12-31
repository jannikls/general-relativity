#define EDGES
#include "tail.cpp"
#include "modes.hpp"
void single_peak(Mode&M){
 // Coefficients of r^7 V' in ascending powers of r-p.
 R a[5],b[4]={0,2*M.d,1},c[3]={M.L*sq(M.p)-M.b*M.p+M.H,2*M.L*M.p-M.b,M.L};
 for(int i=1;i<=2;i++)for(int j=0;j<=2;j++)a[i+j]=a[i+j]+b[i]*c[j];
 bool neg=false;
 for(int k=0;k<=4;k++){
  R t=(k-6)*a[k];if(k<4)t=t+(k+1)*M.p*a[k+1];
  if(arb_is_zero(t.z))continue; if(t<0)neg=true;else need(!neg&&t>0,"multiple peaks");
 }
 need(neg,"bad derivative");
}
R transfer(Mode&M,Geo&g,R top){
 R a(1),c(0),h=R(1)/64;
 for(int i=1;i<1100;i++){
  R u=box(i*h,(i+1)*h),r=1+g.d*cosh(u),G=sq(r)/(g.d*sinh(u));
  R A=lo(G),B=lo((M.L-M.b/r+M.H/sq(r))/G-sq(top)*G);
  if(!(B>0))continue;
  R k=sqrt(A*B)*h,S=sinh(k),D=cosh(k);
  R na=D*a+S*sqrt(A/B)*c;c=D*c+S*sqrt(B/A)*a;a=na;
 }
 need(c>0,"no barrier");return c;
}
R low(Mode&M,Geo&g,R a){
 R c=transfer(M,g,a);
 auto E=energy(g,R("2.7"),box(0,a/g.L),192,false,&M.b,&M.H);
 R alpha=g.x+g.z-E.decay;
 R factor=2*(1+E.jump*exp(g.L*alpha));
 return factor*16*sq(a)*(a+1/(2*g.x))*(a+1/(2*g.z))/sq(c);
}
R high(Mode&M,Geo&g,R F){
 R sum(0);
 for(int j=0;j<16;j++){
  R e=g.L/F*(j+1)/16;
  auto A=energy(g,R("2.45"),box(g.L/F*j/16,e),256,true,&M.b,&M.H);
  R D=A.decay,t=g.L/e;
  if(!(D>0))return R("1e50");
  R B=2*(1+A.jump)/((1-exp(-2*g.x*t))*(1-exp(-2*g.z*t)));
  sum=sum+B*(1+D*t)*exp(-D*t)/sq(D);
 }
 return sum;
}
R rest(Mode&M,Geo&g){
 R a=g.L/15,B=low(M,g,a);
 for(int i=10;i<38;i++){
  R t=g.L*i/150,b=g.L*(i+1)/150;
  R prob(1);
  if(i<23){
   R c=transfer(M,g,b);R u=16*sq(b/c); if(u<1)prob=u;
  }
  auto A=energy(g,R("1.78"),box(t/g.L,b/g.L),128,false,&M.b,&M.H);
  R D=(g.x+g.z)*t-(g.x+g.z-A.decay)*g.L;
  B=B+prob*b*(b-t)*2*(1+A.jump)*exp(-D)/((1-exp(-2*g.x*t))*(1-exp(-2*g.z*t)));
 }
 return B;
}
int main(int argc,char**argv){
 need(argc==7,"charge cutoff lastNumeric F precision scalar");
 prec=atoi(argv[5]);int N=atoi(argv[2]),n=atoi(argv[3]),scalar=atoi(argv[6]);
 for(int l=scalar?0:1;l<N;l++)for(int t=scalar?0:1;t<=(scalar?0:2);t++){
  if(l==1&&t==2)continue;
  Geo g(argv[1],l);Mode M(argv[1],l,t);single_peak(M);
  R pref=(2*l+1)/((scalar?8:4)*sq(pi()*M.m));
  int j=l==0?-12:l==1?1:l==2?2:l==3?3:l;
  std::string Q=argv[1];
  if(Q=="0.992") j=l==1?0:l==2?2:l<=4?3:5;
  else if(Q.size()>6) j=l==0?-12:l==1?-2:l==2?0:l==3?3:std::min(l+1,10);
  R a=R(".0009765625")*power(2,std::abs(j));if(j<0)a=R(".0009765625")/power(2,-j);
  R F=l>n?g.L*38/150:R(argv[4]);
  R left=pref*(l>n?rest(M,g):low(M,g,a)),right=pref*high(M,g,F);
  if(l==9 && t==2 && Q.size()>6 && l<=n){
   R mid=a/2; R c=transfer(M,g,a);
   auto E=energy(g,R("2.7"),box(0,a/g.L),192,false,&M.b,&M.H);
   R I=g.x+g.z-E.decay;
   R cap=2*(1+E.jump*exp(g.L*I))*exp(-(g.x+g.z)*mid);
   left=pref*(low(M,g,mid)+cap*16*sq(a)*(a+1/(2*g.x))*(a+1/(2*g.z))/sq(c));
  }
  need(left>0&&right>0,"invalid edge");
  printf("%s %d %d %d %s %s\n",argv[1],l,t,l>n?99:j,left.str(14).c_str(),right.str(14).c_str());fflush(stdout);
 }
}
