#pragma once
#include "wave.hpp"
namespace flux {
struct Rates {
  R p,s;
  Rates operator+(const Rates &b)const {return {p+b.p,s+b.s};}
  Rates operator*(R a)const {return {a*p,a*s};}
};
R alpha(){return 4*pi();}
R entropy(R n){return (1+n)*log(1+n)-n*log(n);}
// Cauchy disk bound for W at center w, radius d. See SCATTERING.md.
using wave::Mode;
R analytic(Mode m,R w,R d){
  R A=m.dirac()?m.L()+5*m.K():m.L()+std::abs(m.C());
  R k=sqrt(A),r=frac(4,3);
  R C=A*exp(frac(1,3))/3, g=1-2*d;
  R left=exp(2*sqrt(C)/g), deriv=C/g;
  if(m.dirac()){
    R B=m.K()*sqrt(exp(frac(1,3))/3);
    left=1+2*B*exp(2*B)/(1-4*d);
    deriv=m.W(frac(3,4))+2*(w+d);
  }
  R T=2*k/w;
  R right=2*k*exp(2*A/(w*T)+k*asinh(3*T));
  return upper(left*right*(deriv+2*(w+d)+k/r));
}
struct Cell{
  R w,h,err;
  ArbPoly den;
  int count=0;
  bool fd;
  Cell(Mode l,R lo,R hi):w((lo+hi)/2),h((hi-lo)/2),fd(l.dirac()){
    R d=bot(w/2,frac(22,100));
    require(h>0 && 3*h<d,"Chebyshev disk");
    R g=2*analytic(l,w,d)*d/(d-h), q=h/(2*(d-h));
    int n=12;
    while(!(g*power(q,n)<R("1e-19")))++n;
    count=n;
    std::vector<Z> values;
    std::vector<R> cosine;
    for(int j=0;j<4*n;++j)cosine.push_back(cos_pi(frac(j,2*n)));
    for(int j=0;j<n;++j)values.push_back(wave::wronskian(l,w+h*cosine[2*j+1]));
    R E=g*power(q,n), B=0;
    std::vector<Z> poly(1);
    std::vector<R> a={1},b={0,1};
    for(int i=0;i<n;++i){
      Z c=0;
      for(int j=0;j<n;++j)c=c+values[j]*Z(cosine[((2*j+1)*i)%(4*n)]);
      c=c*(i?2:1)/n;
      E=E+radius(c);
      c=center(c);
      if(i>36 || norm(c)<R("1e-22")){E=E+norm(c);}
      else{
        B=B+norm(c);
        poly.resize(i+1);
        for(int j=0;j<=i;++j)poly[j]=poly[j]+Z(a[j])*c;
      }
      if(i<=36){
        std::vector<R> u(b.size()+1);
        for(size_t j=0;j<b.size();++j)u[j+1]=2*b[j];
        for(size_t j=0;j<a.size();++j)u[j]=u[j]-a[j];
        a=std::move(b);b=std::move(u);
      }
    }
    err=upper((2*B+E)*E);
    ArbPoly x,y;
    for(size_t j=0;j<poly.size();++j){
      arb_poly_set_coeff_arb(x.v,j,poly[j].re().v);
      arb_poly_set_coeff_arb(y.v,j,poly[j].im().v);
    }
    arb_poly_mul(x.v,x.v,x.v,precision);arb_poly_mul(y.v,y.v,y.v,precision);
    arb_poly_add(den.v,x.v,y.v,precision);
    require(arb_poly_length(den.v)>0,"empty denominator");
    arb_add_error(arb_poly_get_coeff_ptr(den.v,0),err.v);
  }
  static constexpr int order=10;
  bool jets(R t,R radius, bool remainder, Rates &v)const{
    const int m=order+1;
    ArbPoly D,x,p,u,bose,n,one,l1,l2,s;
    arb_poly_taylor_shift(D.v,den.v,t.v,precision);
    arb_poly_truncate(D.v,m);
    if(!arb_is_positive(arb_poly_get_coeff_ptr(D.v,0)))return false;
    arb_poly_set_coeff_arb(x.v,0,(w+h*t).v);
    arb_poly_set_coeff_arb(x.v,1,h.v);
    arb_poly_scalar_mul(u.v,x.v,alpha().v,precision);
    arb_poly_exp_series(bose.v,u.v,m,precision);
    arb_poly_one(one.v);
    if(fd)arb_poly_add(bose.v,bose.v,one.v,precision);
    else arb_poly_sub(bose.v,bose.v,one.v,precision);
    arb_poly_mullow(D.v,D.v,bose.v,m,precision);
    arb_poly_mul(u.v,x.v,x.v,precision);
    arb_poly_scalar_mul_2exp_si(u.v,u.v,2);
    arb_poly_div_series(n.v,u.v,D.v,m,precision);
    if(arb_poly_length(n.v)==0 || !arb_is_positive(arb_poly_get_coeff_ptr(n.v,0)))return false;
    arb_poly_mullow(p.v,x.v,n.v,m,precision);
    // log(1+2n) for a geometric distribution, -log(1-2n+2n^2) for Bernoulli.
    arb_poly_scalar_mul_2exp_si(u.v,n.v,1);
    if(fd){
      if(!arb_lt(arb_poly_get_coeff_ptr(n.v,0),frac(1,2).v))return false;
      arb_poly_mullow(l1.v,u.v,n.v,m,precision);
      arb_poly_sub(u.v,l1.v,u.v,precision);
    }
    arb_poly_add(u.v,one.v,u.v,precision);
    if(!arb_poly_length(u.v)||!arb_is_positive(arb_poly_get_coeff_ptr(u.v,0)))return false;
    arb_poly_log_series(s.v,u.v,m,precision);
    if(fd)arb_poly_neg(s.v,s.v);
    auto integral=[&](ArbPoly &poly){
      R k,j;
      for(int i=remainder?order:0;i<=(remainder?order:order-2);i+=2){
        arb_poly_get_coeff_arb(j.v,poly.v,i);
        k=k+j*power(radius,i)/(i+1);
      }
      return k;
    };
    v={integral(p),integral(s)};
    return v.p.finite() && v.s.finite();
  }
  Rates integrate(R t=0,R r=1,int depth=0)const{
    Rates a,b;
    if(jets(hull(t-r,t+r),r,true,b)&&abs(b.p)<R("1e-20")&&abs(b.s)<R("1e-19")
       &&jets(t,r,false,a)){
      return Rates{inflate(a.p,upper(abs(b.p))),inflate(a.s,upper(abs(b.s)))}*(2*r*h);
    }
    require(depth<16,"Taylor quadrature");
    return integrate(t-r/2,r/2,depth+1)+integrate(t+r/2,r/2,depth+1);
  }
};
struct Panel{R potential,dx;};
std::vector<Panel> panels(Mode l){
  std::vector<Panel> v;
  R t=frac(1,1048576);
  auto V=[l](R x){return l.V(1/(1+x));};
  while(t<1000000){
    R y=t*frac(9,8);
    v.push_back({bot(V(t),V(y)), y-t+log(y/t)});
    t=y;
  }
  return v;
}
Rates barrier(const std::vector<Panel>&v,R a,R b){
  R f=1,c=0;
  for(const auto &[V,dx]:v){
    if(!(V>b*b))continue;
    R k=sqrt(V-b*b), u=cosh(k*dx),s=sinh(k*dx);
    R t=u*f+s/k*c;
    c=k*s*f+u*c;
    f=t;
  }
  R n;
  if(c>0){
    R ratio=a>0?alpha()*a/expm1(alpha()*a):R(1);
    n=8*b*ratio/(alpha()*c*c);
    if(a>0)n=upmin(n,1/expm1(alpha()*a));
  }else{
    require(a>0,"zero barrier"); n=1/expm1(alpha()*a);
  }
  return Rates{b*n,entropy(n)}*(b-a);
}
Rates high(R a){
  R z=exp(-alpha()*a),t=z/((1-z)*alpha());
  return {t*(a+1/alpha()),t*(alpha()*a+2)};
}
Rates infinite(int m){
  require(m>=16,"infinite tail");
  R k=frac(18,100),a=frac(1,5),d=4;
  require(frac(2,27)>k*k+a*a && frac(9,5)+log(R(10))>d,"barrier constants");
  require(k*d*m>1 && exp(R(-2))<frac(1,3),"sinh");
  R D=2; require(D>72*a/(alpha()*k*k*m),"occupation");
  R x=exp(-2*k*d), y=exp(-alpha()*a);
  require(D>1 && D*power(x,m)<1 && power(y,m)<frac(1,2),"tail constants");
  auto geom=[&](R q){
    R ratio=q*power(frac(m+1,m),3);
    require(ratio<1,"geometric tail");
    return power(R(m),3)*power(q,m)/(1-ratio);
  };
  return Rates{3*a*a*D,3*a*D*(2+2*k*d)}*geom(x)+
         Rates{6*(a+1/alpha())/alpha(),6*(alpha()*a+2)/alpha()}*geom(y);
}
void emit(std::string key,Rates q){
  record("P_"+key,q.p);record("S_"+key,q.s);
}
void mode(Mode l){
  auto v=panels(l);
  R start=std::vector<R>{R("1e-10"),R("0.000007"),R("0.0005"),R("0.0075"),R("0.043"),R("0.12"),R("0.26"),R("0.46"),R("0.68"),R("0.90")}.at(l.l);
  R end=R("4.25");
  R weight=l.deg()/(2*pi());
  emit("IR",barrier(v,0,start)*weight);
  emit("UV",high(end)*weight);
  Rates sum;
  int nodes=0;
  for(R a=start;a<end;){
    R b=bot(a*frac(34,25),a+frac(14,100)); if(!(b<end))b=end;
    Cell cell(l,a,b);nodes+=cell.count;
    auto z=cell.integrate();
    sum=sum+z;
    a=b;
  }
  record("nodes",R(nodes));
  emit("band",sum*weight);
}
void rest(int spin){
  emit("infinite",infinite(44)*(1/(2*pi())));
  for(int l=10;l<44;++l){
    Mode m{spin,l};
    auto v=panels(m);
    Rates s=high(R(5));
    for(int i=0;i<320;i++)s=s+barrier(v,frac(i,64),frac(i+1,64));
    emit("barrier"+std::to_string(l),s*(m.deg()/(2*pi())));
  }
}
}
