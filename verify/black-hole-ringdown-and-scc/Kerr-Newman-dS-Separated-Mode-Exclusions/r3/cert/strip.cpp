// Logarithmic derivative on an exterior loop. See PHASE.md.
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using A=Arb;using Z=Acb;
A sq(A a){ A x;arb_sqr(x.v,a.v,precision);return x;}
A pos(A a){ A x;arb_nonnegative_part(x.v,a.v);return x;}
A big(A a,A b){return upper(hull(a,b));}
A small(A a,A b){return a<b?a:b;} // Both inputs are exact upper endpoints.
// freq inverse z=1/(2t). R labels the critical radius. frac ranges over
// closed dyadic subintervals of [0,1] and scales the allowed damping.
struct Test{
 const A b=A(63)/64,d=-4-b,H=b*b+4*b+13,c1=3*b+d*(4*b+3),nb=(1-b)*(3-b)*(b-d)/4;
 const A e=A(".9922"),o=(e+A("4.5"))/2,rad=o-e;
 const A W=A(".434402153182699721586101833904395390272402825301223377486562");
 const A w=hull(0,sq(W)),L=1/(H+w),eta=nb/(sq(b)+w),g=eta*L+hull(0,A("1e-8"));
 const A mass=hull(0,A(".00325")),sp=hull(0,A(".19"));
 A R,q,j,p,qe,qR,delta,K,E,N,pre,zmax,D,phaseLB,mean0;
 A h2,k2,cm,hm,km,plus,minus,frac;
 bool testphase;
 A F(A x){return (x-b)*(x-1)*(3-x)*(x-d);}
 A fp(A x){return 2*x*(H-2*x*x)+c1;}
 A Q(A x){return sq(x)-4*x*F(x)/fp(x);}
 A J(A x){return 16*sq(x)*F(x)/sq(fp(x));}
 A qc(A x,A r,A u,A v){return (sq(sq(x)-u)-v*F(x))/sq(x-r);}
 Test(A lo,A hi,bool run,A s0,A s1):R(hull(lo,hi)),frac(hull(s0,s1)),testphase(run){
  A f=F(R),df=fp(R),f2=H-6*sq(R),n=R*df-4*f;
  A kk=sq(df)+2*f*df/R-4*f*f2;
  require(f>0&&df>0&&n>0&&kk>0,"stationary sheet");
  q=hull(Q(lo),Q(hi));j=hull(J(lo),J(hi));p=1+j;
  qe=qc(e,R,q,j);qR=qe+p*(R-e)*(e+3*R);
  require(qe>0&&qR>0&&q>A(".88")&&q<A(".998"),"radicand");
  delta=q+sp;
  K=j*(H+sq(W));E=K-sq(q/W);
  N=(q+sq(W))/(W*(1+sq(W)/(H+sq(W))));
  require(N>2&&sq(W)*(1+sq(W)/H)<(1-sq(A(".96")))*sq(N),"angular");
  pre=(q>A(".970"))?A(".92"):A("1.83");
  if(testphase){
    zmax=small(upper(E/(A("1.92")*N)),upper(sqrt(K/(sq(q/(q+sq(W)))+A(".96")))/2));
    require(zmax>0,"empty spin slice");
    D=big(A(".5"),E);
    A w0=2*sq(q)/(j*(H+sqrt(sq(H)+4*sq(q)/j)));
    A U=(H+w0)*(sq(R)+w0)+n/4;
    A G=2*nb*U/((H+w0)*(sq(b)+w0)*sqrt(kk));
    require(G>0&&G<A(".6"),"rate");
    if(R<A("1.013")){
      phaseLB=A(".018")*A("1.92")*lower(N);
    }else phaseLB=lower((A(".5")-G)/zmax);
  }
  // Residue times sqrt(Q(R)), computed using Q'=4pR and Q''=2p.
  A t=4*p*R/qR,v=p/qR;
  A a0=sq(R)+w,l=4*R*f/df;
  A J0=sq(a0)*j+2*delta*L*a0*l+sq(delta*L)*f;
  A J1=4*R*(j*a0+delta*L*(a0+l))+sq(delta*L)*df;
  A J2=j*(2*a0+4*sq(R))+2*delta*L*(a0+l+4*sq(R))+sq(delta*L)*f2;
  A r0=L*f/4-sq(frac*g)*J0/(qR*L);
  A r1=L*(df+2*t*f)/4-sq(frac*g)*J1/(qR*L);
  A r2=L*(f2+2*t*df+(3*v+sq(t)/4)*f)/4-sq(frac*g)*J2/(qR*L);
  mean0=(mass*sq(R)-sq(frac*g)*sp+r2-3*t*r1/2+(15*sq(t)/8-3*v/2)*r0)/sqrt(qR);
 }
 void arc(A th,A wt){
  A cs,sn;arb_sin_cos(sn.v,cs.v,th.v,precision);
  Z x=-Z(rad)*Z(cs,sn),r=Z(o)+x,r2=r*r,l=r-Z(R),B=r2-Z(q);
  Z f=(r-Z(b))*(r-1)*(3-r)*(r-Z(d)),df=2*r*(Z(H)-2*r2)+Z(c1);
  Z del=Z(L)*f,qr=Z(qe)+Z(p)*(r-Z(e))*(r+Z(e+2*R));
  Z root=sqrt(qr),P=l*root,C=-x*P/del,Y=x/P;
  A X=C.re();
  require(X>0&&Y.re()>0,"orientation");
  Z y=Y/Z(X),c=C/Z(X);
  Z ga=Z(L*nb)*(1+(r2-Z(sq(b)))/Z(sq(b)+w))+Z(hull(0,A("1e-8")))*(r2+Z(w));
  Z gd=Z(g*delta),gE=ga*B+gd*del,gEp=2*r*(Z(g)*B+ga)+gd*Z(L)*df;
  Z h=Z(0,-2)*c*gE/(P*P);
  Z u=Z(p)*(r+Z(R))/qr,logp=1/l+u,pp=2*u/l+Z(p)/qr-u*u;
  Z cost=(ga*ga*Z(j/L)+2*gd*ga*B+gd*gd*del)/(P*P);
  Z U=Z(mass)*r2-Z(sq(frac))*(Z(sq(g)*sp)+cost)+Z(frac)*((2*gE*logp-gEp)/P)
      +Z(L)*(df*logp+f*(pp-3*logp*logp/2))/2;
  h=h*Z(frac);
  Z v=y*U;
  A ah=upper(abs(h)),rh=upper(abs(h.re())),h0=sq(ah)/4;
  // Signed metric. Average the two admissible upper roots over reflection.
  A A0=v.re()-sq(abs(h))/4;
  A an=upper(pos(-A0)),ap=upper(pos(A0)),z=pre;
  A loss=ap*(1-2/(1+sqrt(1+4*sq(z)*ap)));
  if(!(A0>0)){
   A u1=1-z*rh,u2=1+z*rh;
   require(u1>0&&sq(u1)>4*sq(z)*an,"pre discriminant");
   loss=big(loss,an*(1/(u1+sqrt(sq(u1)-4*sq(z)*an))+1/(u2+sqrt(sq(u2)-4*sq(z)*an))-1));
  }
  plus=plus+upper(wt*X*(h0+loss));
  if(!testphase)return;
  z=zmax;
  // Positive metric at both ends of a closed negative detuning interval.
  Z m=v-y*Z(A(".32"));
  A top=1-z*rh-2*sq(z)*pos(-m.re());
  require(top>0,"upper gap");
  minus=minus+upper(wt*X*sq(ah+2*z*abs(m.im()))/(4*top));
  Z end=-Z(D/4)*y+Z(hull(0,sq(z)))*v;
  require(end.re()+sq(z*ah/2+abs(end))<0,"lower end");
  A k=big(abs(m),abs(v));
  cm=big(cm,abs(c));hm=big(hm,rh);km=big(km,k);
  k2=k2+upper(wt*X*sq(k));h2=h2+upper(wt*X*sq(ah));
 }
 std::string run(int n){
  plus=minus=cm=hm=km=k2=h2=0;
  A a=0;
  for(int i=1;i<=n;++i){
   A b=power(A(i)/n,3);
   try{arc(pi()*hull(a,b),b-a);}
   catch(const std::exception&ex){throw std::runtime_error(std::string(ex.what())+" arc "+std::to_string(i)+"/"+std::to_string(n));}
   a=b;
  }
  auto fmt=[](A v){return v.str(6);};
  if(!(plus<mean0))throw std::runtime_error("plus "+fmt(plus)+" mean "+fmt(mean0));
  if(!testphase)return std::to_string(n);
  if(!(minus+mean0<A(".32")/sqrt(qR)))throw std::runtime_error("minus "+fmt(minus)+" mean "+fmt(mean0)+" target "+fmt(A(".32")/sqrt(qR)));
  // Disk for y/f, L2 bound and full-turn phase obstruction.
  A z=zmax,a0=1-z*hm,disc=sq(a0)-4*sq(z)*cm*km;
  if(!(disc>0&&a0>0))throw std::runtime_error("cone disc "+fmt(disc)+" km "+fmt(km)+" a0 "+fmt(a0));
  A rho=A("2.001")*km/(a0+sqrt(disc)),mu=a0-sq(z)*cm*rho;
  require(rho*mu>km&&mu>0&&a0>2*sq(z)*cm*rho,"cone radius");
  A err=z*sqrt(k2)/mu*(sqrt(h2)+z*cm*sqrt(k2)/mu);
  if(!(err+A(".0001")<phaseLB))throw std::runtime_error("phase "+fmt(err)+" target "+fmt(phaseLB)+" km "+fmt(km)+" k2 "+fmt(k2));
  return std::to_string(n);
 }
};
// Emit a leaf depth per success in order. 6 signals depth 5 at twice the resolution.
std::string sub(A a,A b,int row,int n,A l,A r,int level){
 try{
   Test t(a,b,row>0,l,r);
   t.run(n); return std::to_string(5-level);
 }catch(const std::exception&err){
   if(level==0){Test t(a,b,row>0,l,r);t.run(2*n);return "6";}
   A midp=(l+r)/2;
   return sub(a,b,row,n,l,midp,level-1)+","+sub(a,b,row,n,midp,r,level-1);
 }
}
int main(int argc,char**argv){
 try{
   Precision bits(192);
   require(argc==5,"inputs");
   int group=std::stoi(argv[1]),count=std::stoi(argv[2]),n=std::stoi(argv[3]),level=std::stoi(argv[4]);
   require(count>0&&count<=4096&&group>=0&&group<5*count/8&&n>0&&n<=16384&&level==5,"job domain");
   auto result=parallel_for_deterministic(8,8,[&](size_t k){
     Precision bits(192);
     int idx=8*group+int(k),row=idx/count,j=idx%count;
     auto at=[&](int i){
       A r[]={A("1.0018"),A("1.01129"),A("1.025"),A("1.060"),A("1.115"),A("1.235")};
       return r[row]+(r[row+1]-r[row])*i/count;
     };
     A a=at(j),b=at(j+1);
     try{
       return sub(a,b,row,n,0,1,level);
     }
     catch(const std::exception& e){return std::string("FAIL-")+std::to_string(idx)+" "+a.str(9)+" "+e.what();}
   });
   std::cout<<group<<" "<<count<<" "<<n;for(auto& x:result){require(!x.starts_with("FAIL"),x.c_str());std::cout<<" "<<x;}
   std::cout<<"\n";
   flint_cleanup_master();return 0;
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
