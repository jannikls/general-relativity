#include <grproof/v5/validated_kernel.hpp>
#include <flint/arb_hypgeom.h>
#include <flint/arb_poly.h>
#include <iostream>
#include <map>
#include <set>
#include <bit>
using namespace grproof;
using namespace std;
using A=Arb;
A q(long n,long d){return A(n)/d;}
A loga(A x){A y;arb_log(y.v,x.v,precision);require(y.finite(),"log");return y;}
A expa(A x){A y;arb_exp(y.v,x.v,precision);require(y.finite(),"exp");return y;}
A sn(A x){A y;arb_sin(y.v,x.v,precision);return y;}
A cs(A x){A y;arb_cos(y.v,x.v,precision);return y;}
A acs(A x){A y;arb_acos(y.v,x.v,precision);require(y.finite(),"acos");return y;}
A B(int j,A x){A y,k(j);arb_hypgeom_bessel_i(y.v,k.v,x.v,precision);require(y>0,"Bessel");return y;}
A F(int g,A x){return g?2*B(1,x)/x:B(0,x);}
A u(int g,A x){return B(g+1,x)/B(g,x);}
int mult(int g,int n){return g?(n+1)*(n+1):2;}
void show(string name,A x,int digits=16){
  require(x.finite(),"show");
  cout<<' '<<name<<'='<<x.canonical(digits);
}
template<class T>A root(T f,A l,A h,int n=175){
  require(f(l)<0 && f(h)>0,"root ends");
  for(int i=0;i<n;++i){
    A m=mid((l+h)/2),z=f(m);
    if(z<0)l=m;
    else if(z>0)h=m;
    else {require(abs(h-l)<q(1,100000000000000L),"root undecided");break;}
  }
  return hull(l,h);
}
A inv(int g,A y){return root([=](A x){return u(g,x)-y;},q(1,1000000),30,214);}

// Laurent coefficient multiplication, then triangular character inversion.
struct Density {
  static constexpr int K=256;
  int g;
  array<A,K+1> c{};
  A tail;
  Density(int group,A beta):g(group){
    A x=4*beta,t=1,b=B(g,x);
    c[0]=1;
    for(int n=1;n<=K;n++){
      c[n]=power(B(g+n,x)/b,4);
      t=t*x/(2*(g+n));
    }
    t=t*x/(2*(K+1+g));
    require(x<26 && t<1,"initial tail");
    tail=upper(2*mult(g,K+1)*power(t,4));
  }
  A mass(int parity)const{
    A s=0;
    for(int n=parity?1:2;n<=K;n+=2)s=s+mult(g,n)*c[n];
    return s;
  }
  A step(){
    ArbPoly p,p2,p4;
    A w[2]{};
    for(int n=K;n>=0;--n){
      A h=c[n];
      if(g){w[n%2]=w[n%2]+(n+1)*h;h=w[n%2];}
      arb_poly_set_coeff_arb(p.v,K+n,h.v);
      arb_poly_set_coeff_arb(p.v,K-n,h.v);
    }
    arb_poly_mul(p2.v,p.v,p.v,precision);
    arb_poly_mul(p4.v,p2.v,p2.v,precision);
    auto coeff=[&](int n){
      A b;arb_poly_get_coeff_arb(b.v,p4.v,4*K+n);return b;
    };
    A norm=1+mass(1)+mass(0);
    A rem=upper(4*tail*power(upper(norm)+tail,3));
    auto raw=[&](int n)->A{
      if(g)return (coeff(n)-coeff(n+2))/(n+1);
      return coeff(n);
    };
    A den=inflate(raw(0),rem);
    require(den>0,"normalizer");
    A rest=rem;
    for(int n=K+1;n<=4*K;n++)rest=rest+mult(g,n)*abs(raw(n));
    tail=upper(power(upper(rest)/lower(den),4));
    for(int n=1;n<=K;n++){
      A r=inflate(raw(n),upper(rem/mult(g,n)))/den;
      c[n]=power(r,4);
    }
    return den;
  }
};
// SU(2) beyond the finite table. p_n=(n+1)^2 c_n <= 5^n/n!
// propagates by the tensor product degree rule. Test also a lower
// envelope on the Wilson target via the first Bessel term.
void allModes(const Density& f,bool testTarget){
  A env=1,lowerWilson=expa(-q(8232,10000)),block=1;
  for(int n=1;n<=Density::K+1;n++){
    env=env*5/n;
    lowerWilson=lowerWilson*q(4116,10000)/(n+1);
    block=block*20/n;
    if(n<=Density::K){
      require((n+1)*(n+1)*f.c[n]<env,"inductive envelope");
      if(testTarget && n>1)require(f.c[n]<lowerWilson,"Wilson comparison");
    }else{
      A out=power(2*block,4);
      require(out<env && out<lowerWilson,"uniform tails");
      require((n+1)*(n+1)*power(block,4)<env,"initial envelope");
    }
  }
}
void flow(){
  A target=u(1,q(8232,10000));
  for(A s:{q(23,10),A(3),A(4),A(6)}){
    A m=u(1,s),y=inv(0,m);
    for(int g:{1,0}){
      A b=g?s:y;
      Density f(g,b);
      cout<<"start "<<g;show("b",b);show("u",m);show("cut",target);cout<<"\n";
      int hit=0,local=0;
      A den=F(g,4*b)/power(F(g,b),4);
      for(int j=1;j<=24;j++){
        A odd=f.mass(1),even=f.mass(0),c=f.c[1];
        require(c>0 && c<1 && f.tail<q(1,1000000000),"flow precision");
        if(!hit){
          if(c<target)hit=j;
          else require(c>target,"scalar threshold");
        }
        if(g)allModes(f,j==hit);
        if(!local && 5*(odd+f.tail)+even+f.tail<1)local=j;
        cout<<"step "<<j;
        show("c1",c);show("c2",f.c[2]);show("c3",f.c[3]);show("odd",odd);
        show("even",even);show("tail",f.tail,25);show("scalar",den);
        cout<<"\n";
        if((g && local && j>=3) || j==24)break;
        den=f.step();
      }
      cout<<"stop "<<g<<" fundamental="<<hit<<" center="<<local<<" allWilson="<<(g?hit:0)<<"\n";
      if(g)require(hit && local,"extend trajectory");
    }
  }
}

#include "flux.cpp"
#include "cell.cpp"
#include "weak.cpp"
#include "slide.cpp"
int main(int argc,char** argv){
  require(argc==2,"bits");int b=stoi(argv[1]);require(b==256||b==512,"precision");
  flint_set_num_threads(1);Precision p(b);
  cout<<"bits "<<b<<"\n";
  for(int n:{2,4})for(int g:{1,0})slide(n,g);
  flow();strong();boxes();cell();weak();
  cout<<"PASS\n";flint_cleanup_master();
}
