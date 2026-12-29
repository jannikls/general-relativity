// Regular synchronous two-spin pencil and fixed-sector thermodynamics.
// All proof decisions use outward balls. No eigensolver tolerance as evidence.
#include <grproof/arb_core.hpp>
#include <array>
#include <iostream>
#include <sstream>
#include <utility>
using namespace grproof;
using R = Arb;

R radius(const R &x){R r;arb_get_rad_arb(r.v,x.v);return r;}
R atanr(R a){arb_atan(a.v,a.v,precision);return a;}
R asinr(R a){arb_asin(a.v,a.v,precision);return a;}
R sinr(R a){arb_sin(a.v,a.v,precision);return a;}
R sq(R a){return a*a;}
R absr(R a){arb_abs(a.v,a.v);return a;}
std::string enc(const R &x){
  require(x.finite() && radius(x)<R("1e-46"),"insufficient radius");
  return x.canonical(44);
}

// Truncate L u=1-x^2 in P_0,...,P_2N. Solve positive-degree rows first.
// Return w=2(1-z)u even at the singular endpoint by continuity.
std::pair<R,R> compensator(R z){
  constexpr int N=96;
  std::array<R,N+1> diag,down,up,v;
  for(int j=1;j<=N;++j){
    int n=2*j;
    R k=z*n*(n-1),h=2*z*n;
    up[j]=k*(n+1)*(n+2)/(2*n+1)/(2*n+3);
    down[j]=(k*n/(2*n+1)+h)*(n-1)/(2*n-1);
    diag[j]=n*(n+1)+2*(1-z)+k*(n+1)*(n+1)/(2*n+1)/(2*n+3)
           +(k*n/(2*n+1)+h)*n/(2*n-1);
  }
  for(int j=N;j>1;--j){
    require(diag[j]>0,"Legendre pivot");
    diag[j-1]=diag[j-1]-down[j]*up[j-1]/diag[j];
  }
  require(diag[1]>0,"first Legendre pivot");
  v[1]=-R(2)/3/diag[1];
  for(int j=2;j<=N;++j)v[j]=-v[j-1]*up[j-1]/diag[j];
  R w0=R(2)/3-down[1]*v[1],we=w0,wp=w0,p=1;
  for(int j=1;j<=N;++j){
    p=-p*(2*j-1)/(2*j);
    we=we+2*(1-z)*p*v[j];
    wp=wp+2*(1-z)*v[j];
  }
  R err=absr(up[N]*v[N]);
  require(err<R("1e-60"),"compensator residual");
  return {inflate(we,err),inflate(wp,err)};
}

std::string arc(int i){
  R a=i==128?R(1):sinr(pi()*i/256),z=a*a,r=1+z,t=z/r,q=sqrt(1-z);
  R I=R(1)/(2*r*r)+R(3)/(4*r)+(i?3*atanr(a)/(4*a):R(3)/4);
  R w=r*sq(1-z)*I,local=R(199)/90-R(137)/60*w;
  R area=local-(i?2:3),Tq=1/r,Teq=3*Tq/(4*sq(pi()));
  // Independent positive truncated series with uniform remainder.
  R sum=1,v=1;
  for(int n=1;n<=220;++n){
    v=v*t*2*(n+2)/(2*n+1);
    sum=sum+v;
  }
  R series=inflate(2*sum/(r*r*r),R("1e-60"));
  require((series-I).contains_zero() && radius(series)<R("2e-60"),"heat integral");
  auto [we,wp]=compensator(z);
  if(!i)require((area+R(241)/45).contains_zero(),"RN area");
  if(i==128){
    require((area-R(19)/90).contains_zero(),"Kerr area");
    require((we-4/(2+pi())).contains_zero(),"Kerr compensator limit");
  }
  std::ostringstream s;
  s<<"arc "<<i;
  for(auto &x : {a,q,local,area,Tq,Teq,R(3)/2,2*q/r,we,wp,4*pi()/(1+z/3),a*((1-z)+r*we)})s<<" "<<enc(x);
  s<<"\n";return s.str();
}

constexpr int bw=4;
using Row=std::array<R,bw+1>;
using Band=std::vector<Row>;
struct Pencil{
  int m,L,n;
  Band x,x2,y;
  std::vector<std::pair<int,int>> labels;
  explicit Pencil(int az,int depth):m(az),L(m+depth-1),n(2*depth-(m==1)),x(n),x2(n),y(n){
    require(m>0 && m<=1000 && depth>=6 && depth<=1000,"matrix range");
    for(int l=m;l<=L+1;++l) for(int s=1;s<=2;++s)if(l>=s)labels.emplace_back(l,s);
    auto F=[&](int l){return sqrt(R((l+1)*(l+1)-m*m)/(2*l+1)/(2*l+3))/(l+1);};
    Band X(n+2);
    for(int i=0;i<n;++i){
      auto [l,s]=labels[i];
      X[i][0]=-R(m*s)/l/(l+1);
      for(int j=i+1;j<n+2 && j<=i+bw;++j){
        auto [k,r]=labels[j];
        if(k==l+1 && s==r) X[i][j-i]=F(l)*sqrt(R(k*k-s*s));
        if(j>=n)continue;
        if(k==l && s==1 && r==2)y[i][j-i]=m*sqrt(R((l-1)*(l+2)))/l/(l+1);
        if(k==l+1 && s==1 && r==2)y[i][j-i]=F(l)*sqrt(R((l+2)*(l+3)));
        if(k==l+1 && s==2 && r==1)y[i][j-i]=-F(l)*sqrt(R((l-1)*l));
      }
    }
    auto get=[&](int i,int j){if(j<i)std::swap(i,j);return j-i<=bw?X[i][j-i]:R(0);};
    for(int i=0;i<n;++i)for(int j=i;j<n && j<=i+bw;++j){
      x[i][j-i]=X[i][j-i];
      // Include paths through L+1 in the last diagonal block.
      for(int k=std::max(0,j-bw);k<=std::min(n+1,i+bw);++k)
        x2[i][j-i]=x2[i][j-i]+get(i,k)*get(k,j);
    }
  }
  Band op(R t)const{
    R c=m*m*t*(5*t-6), b=2*m*sqrt((1-t)*(1-2*t)),d=m*m*t*t;
    Band a(n);
    for(int i=0;i<n;++i){
      auto [l,s]=labels[i];
      R f=s==1?m*(6*t-2):R(2*m);
      for(int j=0;j<=bw && i+j<n;++j)
        a[i][j]=f*x[i][j]-d*x2[i][j]+b*y[i][j];
      a[i][0]=a[i][0]+sq(R(l)+R(1)/2)+c;
    }
    return a;
  }
  // Reverse LDL^T. Tail coupling only meets the last two multiplets.
  int inertia(Band a,R e,R correction)const{
    int count=0;
    for(int i=n-1;i>=0;--i){
      R p=a[i][0]-e;
      if(labels[i].first>=L-1)p=p-correction;
      require(p.disjoint_from_zero(),"ambiguous pivot");
      if(p<0)++count;
      if(i==0)break;
      R inv=1/p;
      for(int j=std::max(0,i-bw);j<i;++j){
        R u=a[j][i-j]*inv;
        for(int k=j;k<i;++k)a[j][k-j]=a[j][k-j]-u*a[k][i-k];
      }
    }
    return count;
  }
  int count(const Band &a,R t,R e)const{
    R W=2*m+m*m*t*t;
    R gap=sq(R(L)+R(3)/2)+m*m*t*(5*t-6)-W-e;
    require(gap>0,"tail not positive");
    int lo=inertia(a,e,0),hi=inertia(a,e,W*W/gap);
    require(lo==hi,"tail ambiguity");
    return lo;
  }
  int count(R t,R e)const{return count(op(t),t,e);}
  R crossing(R e,R left,R right,int rank=0)const{
    require(count(left,e)==rank && count(right,e)>rank,"crossing bracket");
    for(int k=0;k<169;++k){
      R midt=(left+right)/2;
      if(count(midt,e)>rank)right=midt;else left=midt;
    }
    require(count(left,e)==rank && count(right,e)==rank+1,"crossing counts");
    return hull(left,right);
  }
  R eigen(R t,int rank)const{
    auto a=op(t);
    R l=-2*m*m-2*m-1,r=(m+rank+3)*(m+rank+3)+2*m;
    for(int k=0;k<177;++k){
      R e=(l+r)/2;
      if(count(a,t,e)>rank)r=e;else l=e;
    }
    require(count(a,t,l)==rank && count(a,t,r)==rank+1,"isolation");
    return hull(l,r);
  }
};

std::string cut(const Pencil &p,int h,int rank,R a,R b){
  R t=p.crossing(R(h)/4,a,b,rank),spin=sqrt(t/(1-t)),charge=sqrt(1-spin*spin);
  if(h==0 && p.m==2 && !rank)require(t>R(".11")&&t<R(".12"),"first BF range");
  if(p.m>=3 && h<=1)require(t>R(".12"),"ordering");
  std::ostringstream s;
  s<<"cut "<<p.m<<" "<<rank<<" "<<h<<" "<<enc(t)<<" "<<enc(spin)<<" "
   <<enc(charge)<<" "<<enc(asinr(spin))<<"\n";return s.str();
}
std::string sample(int i,int m){
  R t=R(i)/128;
  Pencil p(m,36);
  R d=p.eigen(t,0);
  R re=R(1)/2,im=0;
  if(d>0)re=re+sqrt(d);else im=sqrt(-d);
  std::ostringstream s;
  s<<"sample "<<i<<" "<<m<<" "<<enc(d)<<" "<<enc(d-R(1)/4)<<" "
   <<enc(re)<<" "<<enc(im)<<"\n";return s.str();
}
std::string run(int i){
  int m=i+2;
  Pencil p(m,52);
  std::ostringstream s;
  s<<cut(p,0,0,0,R(1)/5)<<cut(p,1,0,0,R(1)/5);
  if(m>2)s<<cut(p,9,0,0,R(1)/5);
  else{
    Pencil one(1,38);
    require(one.count(R(".06"),R("1.1"))==0,"dipole lower bound");
    s<<cut(one,0,0,R(".45"),R(".49"))<<cut(one,1,0,R(".38"),R(".45"));
    for(int h:{0,1,9})s<<cut(p,h,1,R(".20"),R(".40"));
  }
  for(int j=i;j<=128;j+=32)s<<arc(j);
  for(int j=i+1;j<=64;j+=32)for(int az:{1,2,3})s<<sample(j,az);
  return s.str();
}
int main(int argc,char **argv){
  try{
    Precision bits(384);
    if(argc==2){
      int j=std::stoi(argv[1]);
      require(0<=j&&j<32 && std::to_string(j)==argv[1],"shard index");
      std::cout<<run(j);
    }else if(argc==1){
      for(int j=0;j<32;++j)std::cout<<run(j);
    }else throw std::invalid_argument("expected optional shard");
    flint_cleanup();return 0;
  }catch(const std::exception &e){std::cerr<<e.what()<<"\n";return 1;}
}
