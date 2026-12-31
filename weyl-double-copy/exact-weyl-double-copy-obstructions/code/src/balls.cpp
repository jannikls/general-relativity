#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/flint.h>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include "coeffs.h"
using namespace std;
static thread_local slong prec;
struct B {
  arb_t x;
  B(long v=0){arb_init(x);arb_set_si(x,v);}
  B(const B& v){arb_init(x);arb_set(x,v.x);}
  ~B(){arb_clear(x);}
  B& operator=(const B& v){arb_set(x,v.x);return *this;}
  static B integer(const char* v){B a;if(arb_set_str(a.x,v,prec)) abort(); return a;}
  string str()const{char* p=arb_get_str(x,14,0);string s(p);flint_free(p);return s;}
};
B operator+(const B&a,const B&b){B z;arb_add(z.x,a.x,b.x,prec);return z;}
B operator-(const B&a,const B&b){B z;arb_sub(z.x,a.x,b.x,prec);return z;}
B operator-(const B&a){B z;arb_neg(z.x,a.x);return z;}
B operator*(const B&a,const B&b){B z;arb_mul(z.x,a.x,b.x,prec);return z;}
B operator/(const B&a,const B&b){B z;arb_div(z.x,a.x,b.x,prec);return z;}
B root(const B& a){B z;arb_sqrt(z.x,a.x,prec);return z;}
B sq(const B& a){return a*a;}
B rat(long a,long b){return B(a)/B(b);}
struct Report {
  ostringstream log;
  int nz=0,zeros=0; slong worst=9999;
  void check(const B& v,bool zero,const string& name){
    bool contains=arb_contains_zero(v.x);
    if(!arb_is_finite(v.x)||contains!=zero||
        (zero && !arb_is_zero(v.x) &&
         mag_cmp_2exp_si(arb_radref(v.x),-prec+75)>0)){
      cerr<<"FAIL "<<prec<<" "<<name<<" "<<v.str()<<"\n"; abort();
    }
    if(zero)zeros++;else{nz++;worst=min(worst,arb_rel_accuracy_bits(v.x));}
  }
  template<size_t A,size_t C> void syl(const char* (&a)[A],const char* (&b)[C],string name){
    constexpr int n=A+C-2;
    arb_mat_t m;arb_mat_init(m,n,n);
    for(size_t i=0;i<C-1;i++)for(size_t j=0;j<A;j++)
        arb_set(arb_mat_entry(m,i,i+j),B::integer(a[j]).x);
    for(size_t i=0;i<A-1;i++)for(size_t j=0;j<C;j++)
        arb_set(arb_mat_entry(m,C-1+i,i+j),B::integer(b[j]).x);
    B det;arb_mat_det(det.x,m,prec);arb_mat_clear(m);
    check(det,false,name);log<<name<<" det "<<det.str()<<"\n";
  }
  void backgrounds(){
    syl(case1a,case1b,"A N1 nonzero z=3");syl(case0a,case0b,"A N1 zero z=3");
    int count=0;
    for(int k=-512;k<=512;k++){
      if(k==0||k==17||k==-17||k==-34)continue;
      B u=rat(k,17), den=1+u+u*u;
      B f[3]={-u/den,(1+u)/den,u*(1+u)/den};
      check(sq(f[0])+sq(f[1])+sq(f[2])-1,true,"Kasner vacuum");
      for(int i=0;i<3;i++){
        B a=f[i],b=f[(i+1)%3],c=f[(i+2)%3];
        B A=b*(1-b)-a*(1-a),H=c*(1-c)-a*(1-a);
        check(A*H*(A-H),false,"distinct");
        B x=-H/A,q=(x*(a+b)+a+c)/(1+x);
        check((1+x)*(a+b-q)-(b-c),true,"gap");
        check(x*sq((a-1)*(a+b-q)),false,"Kasner squared curl");count++;
      }
    }
    log<<"Kasner rational parameter/axis cases "<<count<<" (two signs each)\n";
    for(int i=1;i<=128;i++){
      B x=rat(i+3,11),y=rat(2*i+1,19),P=rat(i+5,23),a=y*y,b=x-y,c=x*y,e=P+x;
      B da=P-c*b+e*a,W=(2*da+2*(c*b-e*a))/2;
      check(W-P,true,"III commutator");check(W/sq(x),false,"boosted III");
      B r=4+x,m=1,ca=-9*sq(x)/2,A=-3*x*root(x),J=A*A/(6*m);
      check(24*sq(m)*P*ca,false,"RT null-pair coefficient");
      check(ca,false,"RT aligned linear coefficient");
      check(sq(2*A/r/r)-4*(-6*m/r/r/r)*ca/r/r,false,"RT II disc");
      check(15/(2*sq(r*x-3)),false,"RT mixed exterior curl");
      check(-3*x/(2*r*r),false,"RT III defect");
      B h=1+y,beta=x,w=h-2*beta/root(x),sig=-x*root(x)*w*w/2;
      B Q=3*sig/(2*x)-(-3*root(x)*w*w/4-beta*w);
      check(Q-beta*w,true,"NK transverse derivative");
      check(sq(h)*sq(beta),false,"NK aligned powers");
      B j=1+4*x*y/3, q=1/(1+x);
      B u=q*root(j)/sq(x),uz=u*(-1/x+y/(3+4*x*y));
      check((3/(4*x)+y)*(8*x*x*uz/3+2*x*u)+u/2,true,"NK ODE");
      check(4*3*q/2-3*q-q,false,"NK crossed leading power");
    }
    B cp=B::integer("9194834113")*root(41371)/B::integer("1971716706432");
    for(int sign: {1,-1}){
      check(sign*cp,false,"Khan-Penrose even factor");
      B X=211+sign*15*root(14);
      B num=B::integer("888828905000092469")*root(15)+sign*B::integer("277814375483014217")*root(210);
      B dx=num/(B::integer("257637649640448")*X*root(X));
      check(dx,false,"Khan-Penrose plus");check(-dx,false,"Khan-Penrose minus");
      log<<"collision components up to sign "<<cp.str()<<" "<<dx.str()<<"\n";
    }
  }
  // Jets of true local odd/even master ODE solutions at r. m=0 spin-2 angular polynomials.
  struct Jet{B y,x,t,xx_tt,mu,mumu;};
  Jet mode(int ell,int sign,B w,B r,B m,B mu,B X,B dX){
    B n=(ell+2)*(ell-1)/2,F=1-2*m/r,L=2*(r-3*m)/sq(r),J=ell*(ell+1);
    B U=F/sq(r)*(J-2+6*m/r),d=3*m*F/(r*(n*r+3*m));
    B RW=F/sq(r)*(J-6*m/r);
    B ZE=2*F*(n*n*(n+1)*r*r*r+3*n*n*m*r*r+9*n*m*m*r+9*m*m*m)/(r*r*r*sq(n*r+3*m));
    B dd=F*d*(2*m/(r*r*F)-1/r-n/(n*r+3*m));
    check(ZE-RW-2*dd,true,"Darboux");
    B V=sign==1?RW:ZE,g=sign==1?L:L-2*d,C=sign*6*m*sq(F)/sq(sq(r));
    check(V*U-(2*w+g)*C-4*sq(F)/sq(sq(r))*(n*(n+1)-sign*3*m*w),true,"spin map");
    B Z=dX+w*X,Y=V*X+(2*w+g)*Z, Yx=w*Y+C*X+U*Z;
    B S=1-mu*mu,S1=-2*mu,S2=-2;
    if(ell==3){S2=-6*mu;S1=1-3*mu*mu;S=mu*S;}
    check((1-mu*mu)*S2-2*mu*S1-4*S/(1-mu*mu)+J*S,true,"spin angular");
    return {S*Y,S*Yx,S*w*Y,S*(U*Y-2*L*(Yx-w*Y)),S1*Y,S2*Y};
  }
  void waves(){
    for(int i=1;i<=96;i++){
      B m=rat(i+4,19),r=m*(3+rat(i,13)),z=rat(1,3),F=1-2*m/r,L=2*(r-3*m)/sq(r);
      B Lp=F*(-2+12*m/r)/sq(r);
      Jet a=mode(2,1,rat(1,7),r,m,z,1,rat(5,11));
      Jet b=mode(3,-1,rat(-2,9),r,m,z,rat(4,3),rat(-3,5));
      Jet c{a.y+b.y,a.x+b.x,a.t+b.t,a.xx_tt+b.xx_tt,a.mu+b.mu,a.mumu+b.mumu};
      int idx=0;
      for(Jet j:{a,b,c}){
        B Y=j.y,G=1-z*z,D=sq(j.x)-sq(j.t);
        B A=2*Y*(j.xx_tt+L*(j.x-j.t))-D+F/sq(r)*(2*Y*(G*j.mumu-2*z*j.mu)-G*sq(j.mu)-4*sq(Y)/G);
        B H=Y*j.xx_tt-D-Lp*sq(Y);
        check(Y,false,"nonzero wave");check(A,false,"wave A PDE");check(H,false,"wave B transport");
        if(i==1)log<<"wave "<<idx<<" branch A "<<A.str()<<" B "<<H.str()<<"\n";
        idx++;
      }
      for(int k=2;k<20;k++){
        B j=rat(k,2),V=F/sq(r)*(sq(j)-1+3*m/r),B0=F/sq(r)*(j+1-3*m/r);
        B dF=2*m*F/sq(r), dV=V*(dF/F-2*F/r)-3*m*sq(F)/sq(sq(r));
        B dB=B0*(dF/F-2*F/r)+3*m*sq(F)/sq(sq(r));
        check(dV/V*B0-dB,false,"A compatibility constant");
        check(dV/V*B0-dB+3*m*j*(j+1)*sq(F)/(sq(r)*r*(3*m+(sq(j)-1)*r)),true,"A identity");
      }
      check(sq(3*m/2)-6*m*(3*m/2)+6*m*m,false,"A last");
      check(-24*m*m+3*sq(6*m)+12*m*m,false,"B last");
    }
    log<<"96 odd l=2 and 96 even l=3 jets plus 96 sums; 1728 leading harmonic tests\n";
  }
};
void run(slong bits,string& output){
  prec=bits;Report r;r.log<<"precision "<<prec<<" bits\n";
  r.backgrounds();r.waves();
  r.log<<"zero enclosures "<<r.zeros<<" exclusions "<<r.nz<<" min relative accuracy of exclusions "<<r.worst<<" bits\n";
  if(r.worst<prec-100)abort();
  output=r.log.str();flint_cleanup();
}
int main(){
  flint_set_num_threads(1);
  cout<<"FLINT "<<flint_version<<" two std::thread workers\n";
  string a,b;thread t(run,256,ref(a)),u(run,512,ref(b));t.join();u.join();
  cout<<a<<b<<"PASS\n";
  flint_cleanup_master();
}
