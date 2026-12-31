#include "base.hpp"
// Deterministic stress tests, including the derivative of the b,delta map.
// Each test uses real balls. The sample maxima are NOT domain bounds.
struct Jet{
 A v,b,t;Jet(A x=0,A y=0,A z=0):v(x),b(y),t(z){}
 Jet(int x):v(x){}
};
Jet operator+(const Jet&x,const Jet&y){return {x.v+y.v,x.b+y.b,x.t+y.t};}
Jet operator-(const Jet&x,const Jet&y){return {x.v-y.v,x.b-y.b,x.t-y.t};}
Jet operator*(const Jet&x,const Jet&y){return {x.v*y.v,x.v*y.b+x.b*y.v,x.v*y.t+x.t*y.v};}
Jet operator/(const Jet&x,const Jet&y){A a=x.v/y.v;return {a,(x.b-a*y.b)/y.v,(x.t-a*y.t)/y.v};}
Jet rt(const Jet&x){A a=sqrt(x.v);return {a,x.b/(2*a),x.t/(2*a)};}
A cosine(A t){A c;arb_cos(c.a,t.a,prec);return c;}
A sine(A t){A c;arb_sin(c.a,t.a,prec);return c;}
A arcsine(A t){A c;arb_asin(c.a,t.a,prec);return c;}
struct Stats{
 A root,hel,pot,relb,dg,dt,energy,jac;
 int n=0;
 void hit(A f,A h,A w,A rh,A hb){
  check(0<rh&&0<hb,"denominator");
  root=hi(root,ab(f-w)/rh);hel=hi(hel,ab(h)/hb);
  pot=hi(pot,ab(sq(f)-sq(w)+h)/(2*ab(w)*rh+sq(rh)+hb));n++;
 }
 void shift(Jet B,Jet R,Jet D,A b,A t,A xi,A C,A x){
  A J=(B.b*D.t-B.t*D.b)*sq(B.v/b);
  A jp=b<q(5,100)?q(4,100):q(1,1000)+3*sq(x);
  jac=hi(jac,ab(J-1)/jp);relb=hi(relb,ab(B.v/b-1));
  dg=hi(dg,ab(R.v/sqrt(B.v)-1/sqrt(xi)));
  dt=hi(dt,ab(sq(B.v)+pow(R.v,4)/4-R.v*D.v-t));
  energy=hi(energy,ab(C)/(q(5,1000)+558*sq(x)));
 }
 void report(const char* tag){
  printf("%s %d columns root hel potential rel_b gamma t C/allowance J/allowance\n",tag,n);
  for(A v:{root,hel,pot,relb,dg,dt,energy,jac}){check(arb_is_finite(v.a),"finite");v.print(12);printf(" ");}puts("");
 }
};
int main(int argc,char**argv){
 init(argc,argv); Stats plain,site,even;int counter=0,broken=0,broken2=0,helbad=0;A peak=0;
 for(int pow10:{8,9,10}){
 A a=pow(A(10),-pow10),a2=sq(a),d=sqrt(1-a2),th=d*(1+d)/2;
 for(int sg:{-2,2}){
 auto potential=[&](A s,A p,A t){
  A c=cosine(a*s),X=sine(a*s)/a,mu=sq(p)*sq(1+d)*d/4;
  A F=(mu*sq(X)+d*(sq(p)/4-t)+sg*a2*X)/(c*sqrt(p*th));
  A H=(4*sg*mu*X+2*a2-a2*(1+1/sq(c))/4)/(p*th);
  return pair<A,A>{F,H};
 };
 for(int pp:{5,50,100,1000,2000,5000,10000,30000,50000,100000,120000,240000,2400000})
 for(int tt:{-40,-15,-1,0,1,15,40})for(int iw:{-40,-14,-2,0,2,14,40}){
  A p=q(pp,100000),t=q(tt,10),k=t-sq(p)/4,w=iw,g=sqrt(p),s2=(w*g+k)/sq(p);if(!(0<s2))continue;
  for(int j:{-1,1}){
   A s=j*sqrt(s2),z=ab(s);auto [F,H]=potential(s,p,t);
   A r=q(102,100)*a2*(sq(p*s2)/6+ab(k)*s2/2+2*z+sq(p)*s2+ab(k))/g;
   plain.hit(F,H-4*sg*p*s,w,r,a2*(q(816,100)*p*z*(s2/6+1)+3/p));
  }
 }
 for(int xx:{100,300,1000,10000,100000,500000,1000000})
 for(int ib:{5,6,9,12,20,40,49,50,51,70,100,200,500,900,1200,1800,2000,3000,4700})
 for(int id:{-60,-40,-20,-10,-3,-1,0,1,3,10,20,40,60}){
  A xi=xx,b=q(ib,1000),p=b/xi,g=sqrt(p),x=a*xi,c=sqrt(1-sq(x)),s0=arcsine(x)/a;
  A t=sq(b)+sq(p)/4-g*id;if(4<ab(t))continue;
  Jet B(b,1,0),D(A(id),0,1),P=B/xi,L=rt(P*th),mu=P*P*(sq(1+d)*d/4);
  Jet n=mu*sq(xi)+d*(rt(P)*D-B*B)+sg*a2*xi,np=2*mu*xi+sg*a2;
  Jet F0=n/(L*c),bb=(np+a2*xi*n/sq(c))/(2*L*L);
  Jet r=(mu*c+a2*(n+xi*np)/(2*c)+sq(a2*xi)*n/pow(c,3))/(L*L*L);
  Jet hp=(4*sg*mu*c-sq(a2)*xi/(2*pow(c,3)))/(L*L*L);
  Jet eta=(hp-4*sg*r)/(4*bb),del=F0+eta;
  A C=potential(s0,p,t).second-4*sg*bb.v-2*eta.v*F0.v-sq(eta.v);
  site.shift(bb,r,del,b,t,xi,C,x);
  if(pow10==8&&sg==2&&xx==1000000&&ib==5&&id==60){
   puts("endpoint b'/b, p'/p, delta', C");for(A v:{bb.v/b,sq(r.v)/p,del.v,C})v.print(15);puts("");
   check(b<bb.v && p<sq(r.v) && 60<del.v,"shift counterexample");counter++;
  }
  Jet q0=L*s0,n0=n-sg*a2*xi,ge=n0/(L*c);
  Jet rp=(2*mu*xi+a2*xi*n0/sq(c))/(2*L*L*q0);
  bool ok=a2*(abs(id)+1)/(2*p*g)<q(1,100000);
  if(ok)even.shift(q0*rp,rp,ge,b,t,xi,0,x);
  for(int iw:{-40,-14,-2,0,2,14,40}){
   A w=iw,disc=sq(bb.v)-r.v*(F0.v-w);
   if(0<disc)for(int j:{-1,1}){
    A v=(-bb.v+j*sqrt(disc))/r.v,Q=ab(v);if(!(pow(A(10),-7)<Q))continue;
    auto [f,h]=potential(s0+v/L.v,p,t);
    A rho=q(101,100)*a2*(2*xi*pow(Q,3)/3+pow(Q,4)/(6*g)+abs(id)*sq(Q)/(2*p));
    A hel=q(101,100)*a2*(10*xi+2*abs(id)/(b*g))*sq(Q);
    // Compare the unshifted Taylor root and the helicity error after folding the slope into a square.
    A wh=F0.v+2*bb.v*v+r.v*sq(v);
    A hres=h-C-4*sg*(bb.v+r.v*v)-2*eta.v*wh-sq(eta.v);
    A err=ab(sq(f)-sq(wh)+hres),den=2*ab(wh)*rho+sq(rho)+hel;
    A test=err/(den+sq(rho)+pow(A(10),-40));
    if(peak<test)peak=test;
    auto witness=[&](const char*tag){
     printf("%s a=1e-%d sg=%d xi=%d b=%d/1000 delta=%d w=%d branch=%d q, hel ratio, total ratio, reinforced ratio, t\n",tag,pow10,sg,xx,ib,id,iw,j);
     for(A val:{v,ab(hres)/hel,err/den,test,t})val.print(15);puts("");
    };
    if(2*hel<ab(hres)&&!helbad++)witness("helicity");
    if(den<err&&!broken++)witness("paper");
    if(1<test&&!broken2++)witness("testmatch");
    site.hit(f,hres,wh,rho,hel);
   }
   A z=sq(q0.v)+(w-ge.v)/rp.v;if(!ok||!(0<z))continue;
   A sm=sqrt(sq(xi)+(41+abs(id))/(p*g));
   for(int j:{-1,1}){
    A v=j*sqrt(z);auto [f,h]=potential(v/L.v,p,t);
    A rho=q(105,100)*a2*sq(ab(w)+abs(id))/(6*p*g)+q(21,10)*a2*sm/g;
    even.hit(f,h-4*sg*rp.v*v,w,rho,q(105,10)*p*a2*pow(sm,3));
   }
  }
 }
 }}
 check(counter==1,"endpoint");plain.report("unmatched");site.report("site");even.report("even");
 printf("helicity > 2 allowance %d, basic allowance failures %d, reinforced failures %d peak ",helbad,broken,broken2);peak.print(12);puts("");
}
