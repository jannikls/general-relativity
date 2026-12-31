#include "ball.hpp"
// Ground spin +2, m=2. Trial vector from a band solve. Only the certified
// residual and a lower bound on the complementary compression are trusted.
constexpr int N=24;
struct Ang {R E,gp,ge;};
Ang angular(R c) {
 array<R,N+2>A,B,t,u,v,d,b,x;
 for(int i=0;i<N+2;i++){
  int j=i+2;
  A[i]=rat(-4,j*(j+1)); B[i]=(j*j-4)/sqrt(R(j*j*(4*j*j-1)));
 }
 for(int i=0;i<N;i++){
  t[i]=R((i+2)*(i+3))+4*c*A[i]-sq(c)*(sq(A[i])+sq(B[i])+sq(B[i+1]));
  u[i]=B[i+1]*(4*c-sq(c)*(A[i]+A[i+1])); v[i]=-sq(c)*B[i+1]*B[i+2];
 }
 auto reduce=[&](const R&e,bool bound){
  for(int i=N-1;i>=int(bound);--i){
   d[i]=t[i]-e;b[i]=u[i];
   if(bound&&i>=N-2)d[i]=d[i]-1;
   if(i+2<N){d[i]=d[i]-sq(v[i])/d[i+2];b[i]=b[i]-v[i]*b[i+1]/d[i+2];}
   if(i+1<N)d[i]=d[i]-sq(b[i])/d[i+1];
   if(!(d[i]>0))return false;
  }
  return true;
 };
 // Low-cost trial eigenvalue via bisection. Midpoints here are guesses only.
 double l=-20,h=8;
 for(int it=0;it<56;it++){
  double m=(l+h)/2,di[N+2]={},bi[N+2]={};bool ok=true;
  for(int i=N-1;i>=0;i--){
   di[i]=t[i].dbl()-m;bi[i]=u[i].dbl();
   if(i+2<N){di[i]-=v[i].dbl()*v[i].dbl()/di[i+2];bi[i]-=v[i].dbl()*bi[i+1]/di[i+2];}
   if(i+1<N)di[i]-=bi[i]*bi[i]/di[i+1];
   if(di[i]<=0){ok=false;break;}
  }
  if(ok)l=m;else h=m;
 }
 R e;arb_set_d(e.v,l);
 for(int k=0;k<2;k++){
  reduce(e,false);x[0]=1;
  for(int i=1;i<N;i++)x[i]=-(b[i-1]*x[i-1]+(i>1?v[i-2]*x[i-2]:R(0)))/d[i];
  R norm;for(int i=0;i<N;i++)norm=norm+sq(x[i]);
  e=mid(e+d[0]/norm);
 }
 R norm;for(int i=0;i<N;i++){x[i]=mid(x[i]);norm=norm+sq(x[i]);}
 for(int i=0;i<N;i++)x[i]=x[i]/sqrt(norm);
 R res,P,H,y0,y1=sqrt(rat(5,2))/4;
 for(int i=0;i<N+2;i++){
  R z=(t[i]-e)*x[i];
  if(i>=1)z=z+u[i-1]*x[i-1];
  if(i>=2)z=z+v[i-2]*x[i-2];
  if(i+1<N)z=z+u[i]*x[i+1];
  if(i+2<N)z=z+v[i]*x[i+2];
  res=res+sq(up(z));
  if(i<N){
   P=P+(i%2?-1:1)*sqrt(rat(2*i+5,2))*x[i];H=H+y1*x[i];
   R yn=(-A[i]*y1-B[i]*y0)/B[i+1];y0=y1;y1=yn;
  }
 }
 R r=up(sqrt(res)),pot=sq(c)+4*c;
 CHECK(r<dec("1e-18"));CHECK((N+2)*(N+3)-pot-e-3>sq(pot));
 CHECK(reduce(e+3,true)); // second eigenvalue >= e+3
 R pe=(1+up(e)+pot)*r+2*r;
 return {err(e,r),sq(err(P,pe)),2*sq(err(H,pe))};
}
// Three-term confluent-Heun recurrence, factoring BOTH indicial powers.
// At real w only moduli of connection coefficients are used.
R lower(const Z&z){mag_t b;mag_init(b);acb_get_mag_lower(b,z.v);R r;arf_set_mag(arb_midref(r.v),b);mag_clear(b);return r;}
struct Pair {V sol;R S,T;};
Pair local(int side,bool in,R a,R d,Z w,Z Q,bool major) {
 Z I(0,1),al=I*w;R D=side*2*d,rh=1+D/2;
 Z k=2*rh*w-2*a, ko=2*(2-rh)*w-2*a;
 Z mu=in?-I*k/D:2+I*k/D,nu=2-I*ko/D, sum=mu+nu;
 Z b0=sum*(sum-3)+al*D*(2*mu-1)+2*w*(2*w*rh-2*a)+4*sq(w)+4*al*(rh-1)-Q+2;
 Z b1=2*al*(sum-1)+4*sq(w)+4*al, aa=2*(sum-1)+2*al*D;
 Z last=0,z=1,U=1,W=0;R lastM=0,M=1,S=1,T=0;
 int nmax=major?144:168;
 for(int n=1;n<=nmax;n++) {
  Z A=(n-1)*(n-2+aa)+b0, B=D/2*(2*al*(n-2)+b1),den=2*n*(n+2*mu-2);
  if(major){
   R L=lower(den);CHECK(L>0);
   R h=up((up(A)*M+up(B)*lastM)/L);lastM=M;M=h;S=S+M;T=T+n*M;
  }else{
   Z h=(A*z-B*last)/den;last=z;z=h;U=U+z;W=W+n*z;
  }
 }
 R j=nmax+1,q=rat(4,5),den=2*j*(j-up(2*mu-2));CHECK(den>0);
 CHECK(j*(j+up(aa))+up(b0)+d*(2*up(al)*j+up(b1))/q<q*den);
 R cap=major?mx(M,lastM*q):mx(up(z),up(last)*q);
 R es=4*cap,et=(4*nmax+20)*cap;
 Z der=mu-nu-al*D/2;
 R amp=(in?R(1):sq(d))/4;
 if(major)return {{},up(amp*(S+es)),up(amp*(T+et+up(der)*(S+es)))};
 Z y=err(U,es);return {{amp*y,(-side)*amp*(err(W,et)+der*y)},{},{}};
}
struct Mode {R spec,both,eq;};
Mode point(R a,R d,R w,bool probe=false,int mutation=0) {
 R c=a*w,p=1+d,r=1-d,k=2*p*w-2*a,h=2*r*w-2*a,D=4*sq(d);
 CHECK(k>0&&h<0);Ang g=angular(c);
 R Q=g.E+sq(c)-4*c;
 R C=(sq(Q)+8*c-4*sq(c))*(sq(Q-2)+72*c-36*sq(c))+(2*Q-1)*(96*sq(c)+(mutation==3?96:-96)*c)+144*sq(w*d);
 CHECK(C>0);
 auto sol=[&](int side,bool in){return local(side,in,a,d,Z(w),Z(Q),false).sol;};
 V f=sol(1,true),b=sol(1,false),y=sol(-1,false);
 R dh2=(4+sq(h/d))*4*sq(sq(d)/4); // determinant for (a,d a')
 R den=-h*(4*sq(h)+D)*dh2;
 R U=norm2(det(f,y))*k*(4*sq(k)+D)/den;
 R Vv=norm2(det(b,y))*sq(D)*C/(16*k*(D+sq(k))*(D+4*sq(k))*den);
 R X=pi()*k/d,Y=-pi()*h/d*(mutation==2?p/r:R(1));
 if(probe){record("current_1",Vv-U);record("det_ratio",norm2(det(sol(-1,true),y))/dh2);}
 if(!mutation){CHECK(arb_contains_si((Vv-U).v,1));CHECK(rad(Vv-U)<dec("1e-10"));}
 R spec=-h/(4*r)*((U+Vv)*(1-1/sinh(X))-coth(Y));
 return {spec,spec*g.gp,spec*g.ge/(mutation==4?2:1)};
}
R majorant(R a,R d,R w0,R hw){
 // rho=4, both semi-axes <= 17h/8
 R radius=hw*17/8,wu=w0+radius,p=1+d,r=1-d,c=a*wu;
 Ang g=angular(a*w0);
 R dv=a*radius*(4+2*c);CHECK(dv<rat(1,2));
 Z w=err(Z(w0),radius),E=err(Z(g.E),dv),Q=E+sq(w*a)-4*a*w;
 Z k=2*p*w-2*a,h=2*r*w-2*a;R D=4*sq(d);
 R X=lo(pi()*k.re()/d),Y=lo(-pi()*h.re()/d);CHECK(X>0&&Y>0);
 R C=(sq(up(Q))+8*c+4*sq(c))*(sq(up(Q-2))+72*c+36*sq(c))+up(2*Q-1)*(96*sq(c)+96*c)+144*sq(wu*d);
 Pair f=local(1,true,a,d,w,Q,true),b=local(1,false,a,d,w,Q,true),y=local(-1,false,a,d,w,Q,true);
 auto J=[&](Pair &u){return sq(u.S*y.T+u.T*y.S);};
 R DH=lower(2+Z(0,1)*h/d)*lower(2-Z(0,1)*h/d)*4*sq(sq(d)/4);
 R den=4*lower(h)*lower(h+Z(0,d))*lower(h-Z(0,d))*DH,denG=64*lower(k)*lower(k+Z(0,2*d))*lower(k-Z(0,2*d))*lower(k+Z(0,d))*lower(k-Z(0,d));
 CHECK(den>0&&denG>0);
 R UV=(J(f)*up(k*(4*sq(k)+D))+J(b)*sq(D)*C/denG)/den;
 R M=up(h)/(4*r)*(UV*(1+1/sinh(X))+coth(Y));
 return up(4*sq(2+up(g.E)+sq(c)+4*c)*M);
}
void bands(int spin,int l,int h,int panels,int n){
 R a=rat(spin,1000),d=sqrt(1-sq(a)),r=1-d,kap=d/(2*r);
 R pref=1/(8*sq(pi())*r*sq(kap)),half=rat(h-l,2000*panels);
 R P,H,M,eps;vector<R>X(n),W(n);
 for(int i=0;i<n;i++)arb_hypgeom_legendre_p_ui_root(X[i].v,W[i].v,n,i,prec);
 for(int j=0;j<panels;j++){
  R wc=rat(l,1000)+(2*j+1)*half;
  R m=majorant(a,d,wc,half);
  M=mx(M,m);eps=eps+half*8*m/(pw(R(4),2*n)*rat(3,4));
  for(int i=0;i<n;i++){
   auto pt=point(a,d,wc+half*X[i]);
   P=P+half*W[i]*pt.both;H=H+half*W[i]*pt.eq;
  }
 }
 string tag=to_string(spin);
 record(tag+"_M",M);record(tag+"_quad_error",pref*eps);
 R band=err(P,eps)*pref;record(tag+"_pole",band);record(tag+"_equator",err(H,eps)*pref);
 R c=1+d,z=a*kap;
 for(int L=2;L<=12;L++){
  R bill=(pi()/2)/(1-rat(25,432))/(8*sq(pi())*r)*
   ((L*(L+1)+sq(c)+8*c)/12+(2*c+8)*z/sqrt(R(1440))+sq(z)/120);
  record(tag+"_through_"+to_string(L),band-bill);
 }
 if(spin==900)CHECK(band>dec("0.3062"));
}
#ifndef LAT_ONLY
int main(int argc,char**argv){
 CHECK(argc>=2);prec=atoi(argv[1]);cout<<"FLINT "<<FLINT_VERSION<<" precision "<<prec<<endl;
 if(argc==7){bands(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),atoi(argv[5]),atoi(argv[6]));return 0;}
 R a=rat(9,10),d=sqrt(1-sq(a));
 if(argc==3){
  int ix=atoi(argv[2]);
  auto v=point(a,d,1,false,ix);
  bool ok= v.spec>dec("0.57385404601")&&v.spec<dec("0.57385404602");
  if(ix==4)ok=arb_overlaps(v.eq.v,point(a,d,1).eq.v);
  if(!ok){record("rejected_"+to_string(ix),ix==4?v.eq:v.spec);return 65;}
  return 0;
 }
 for(int w:{750,1000,1400}){auto z=point(a,d,rat(w,1000),true);record("density_"+to_string(w),z.spec);}
}
#endif
