#include "real.hpp"
// Bounds for BOTH axial families and the scalar, l >= N.
// The angle is split into n subintervals on half an ellipse.
struct Geo {
 R Q,q,d,p,m,x,z,L,s,b;
 Geo(const char* charge,int N):Q(charge),q(sq(Q)),d(sqrt(1-q)),p(1+d),m(1-d),
  x(pi()*sq(p)/d),z(pi()*sq(m)/d),L(N+R(1)/2),s(1/L),
  b(3*sq(s)+s*sqrt(4*q+9*sq(d*s))){}
};
// over lambda >= L and v=w/lambda in [0,vmax]
R barrier(const Geo&g,R vmax,R &slope){
 R a(1),c(0); slope=0;
 int n=256; R h=R(1)/64;
 for(int i=1;i<=n;++i){
  R u=box(i*h,(i+1)*h),r=1+g.d*cosh(u),G=sq(r)/(g.d*sinh(u));
  R A=lo(G),B=lo((1-sq(g.s)/4-g.b/r-2*g.q*sq(g.s/r))/G-sq(vmax)*G);
  if(!(B>0))continue;
  R k=sqrt(A*B)*h,H=k*g.L,S=sinh(H),D=cosh(H);
  slope=slope+k*S/D;
  R na=D*a+S*sqrt(A/B)*c;
  c=D*c+S*sqrt(B/A)*a; a=na;
 }
 need(c>0,"empty barrier");return c;
}
struct Rate{R decay,jump;};
// high uses k=lambda/w; low uses v=w/lambda. y=d cosh(a).
Rate energy(const Geo&g,R y,R band,int n,bool high,const R *bb=nullptr,const R *hh=nullptr){
 R w=sqrt(sq(y)-sq(g.d)),h=pi()/n,S(0),J(1),old,first;
 R m2=high?sq(band):R(1),w2=high?R(1):sq(band);
 for(int j=0;j<n;++j){
  R t=box(j*h,(j+1)*h),c=cos(t),s=sin(t);
  C r(1+y*c,w*s),D(w*c,y*s);
  C inv=C(1)/r, G=sq(r)/D;
  // C0 / lambda^2 interval. The same ellipse works for the three families.
  C U=1-box(-g.b-2*sq(g.s),g.b+2*sq(g.s))*inv+
     box(0,6*g.q*sq(g.s))*sq(inv)-C(sq(g.d)*box(0,sq(g.s))/4)/sq(D);
  if(bb) U=1+sq(g.s)*(-(*bb+2)*inv+(*hh+2*g.q)*sq(inv)-C(sq(g.d)/4)/sq(D));
  C H=m2*U-w2*sq(G);
  double hval=std::hypot(H.re().val(),H.im().val());
  R a(std::sqrt(std::max(.004,hval)));
  if(j==0)first=a;
  else if(old<a) J=J*a/old;
  old=a;
  S=S+upper(H-sq(a))/(2*a);
 }
 // full circuit in the balanced norm, variation cost is total variation of log(a) on the half.
 // recompute variation using upward factors on half and endpoint ratio
 R cost=sq(J)*first/old;
 return {lo(g.x+g.z-2*h*S),up(cost)};
}
R geom(R start,R decay,R L){
 R ratio=power(1+1/L,3)*exp(-decay);
 need(decay>0 && ratio<1,"nondecay");return start/(1-ratio);
}
R uv(const Geo&g,R F,R theta){
 R J=(1/g.m-1/g.p)*theta/sin(theta)*
   sq(g.L)*(1+g.b/(g.m*cos(theta/2))+4*g.q*sq(g.s/(g.m*cos(theta/2))));
 R a=theta*sq(g.m)/g.d,P=J/(2*F)*exp(J/F);
 auto moment=[&](R b){return (1+b*F)*exp(-b*F)/sq(b);};
 return sq(P)*moment(2*a)+moment(2*g.z)/(1-exp(-2*g.z*F));
}
#ifndef EDGES
int main(int argc,char**argv){
 need(argc==4,"Q N prec");prec=atoi(argv[3]);int N=atoi(argv[2]);need(N>=10,"small N");
 Geo g(argv[1],N);R L=g.L,q=g.q,v=R(1)/10;
 R r,c=barrier(g,v,r),W=L*v;
 auto E=energy(g,R("1.65"),box(0,v),384,false);
 R I=g.x+g.z-E.decay;
 R low=geom(16*sq(W+1/(2*g.x))*sq(W+1/(2*g.z))*2*(1+E.jump)*exp(I*L)/(L*sq(c)),2*r-I,L);
 R mid(0),high(0);
 for(int j=10;j<25;j++){
  R a=R(j)/100,e=R(j+1)/100;
  auto A=energy(g,R("1.65"),box(a,e),384,false);
  R D=(g.x+g.z)*a-(g.x+g.z-A.decay);
  R t=a*L;
  R B=2*(1+A.jump)/((1-exp(-2*g.x*t))*(1-exp(-2*g.z*t)));
  mid=mid+geom(2*L*sq(e*L)*B*exp(-D*L),D,L);
 }
 R least(1000);
 for(int j=0;j<100;j++){
  R a=R(j)/25,e=R(j+1)/25;
  R y=j<7?R("1.05"):j<17?R("1.07"):j<34?R("1.15"):j<62?R("1.22"):j<84?R("1.38"):R("1.5");
  auto A=energy(g,y,box(a,e),j<17?1536:512,true);
  R D=A.decay,t=L/e;
  R B=2*(1+A.jump)/((1-exp(-2*g.x*t))*(1-exp(-2*g.z*t)));
  if(D/e<least)least=D/e;
  if(!(D>0))fprintf(stderr,"bad %d\n",j);
  high=high+geom(2*L*B*(1+D*t)*exp(-D*t)/sq(D),D/e,L);
 }
 R pref=1/(2*sq(pi()*g.m));
 R F=1000*g.d/sq(g.m)+200*L;
 R tailUV=pref*sq(R(N))*uv(g,F,R("1.4"));
 R total=pref*(low+mid+high);
 need(total>0&&tailUV>0,"invalid total");
 printf("%s\t%d\t%ld\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",argv[1],N,prec,
  c.str(10).c_str(),r.str(10).c_str(),I.str(10).c_str(),least.str(10).c_str(),(pref*low).str(10).c_str(),(pref*mid).str(10).c_str(),(pref*high).str(10).c_str(),total.str(14).c_str(),F.str(12).c_str(),tailUV.str(10).c_str());
}
#endif
