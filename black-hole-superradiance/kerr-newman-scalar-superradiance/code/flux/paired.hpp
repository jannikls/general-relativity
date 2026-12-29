// Paired radial cells, extending the Kerr GEN3 action construction.
// All inequalities below are for entire bins, including the two faces.
#include <grproof/heun_leaver.hpp>
#include <iostream>
#include <sstream>
using namespace grproof;
namespace neutral {
using R=Arb;
R sq(R x){return x*x;}
R lo(R a,R b){return lower(a)<lower(b)?lower(a):lower(b);}
R hi(R a,R b){return upper(a)>upper(b)?upper(a):upper(b);}
// Outward extrema: lo/hi enclose a minimum from below / maximum from above.
// These duals are needed for caps on costs and floors on available reserves.
R min_up(R a,R b){return upper(a)<upper(b)?upper(a):upper(b);}
R max_down(R a,R b){return lower(a)>lower(b)?lower(a):lower(b);}
#define REAL_FN(f) R f(R x){R t;arb_##f(t.v,x.v,precision);return t;}
REAL_FN(exp)
REAL_FN(sinh)
REAL_FN(asinh)
REAL_FN(tanh)
REAL_FN(log)
#undef REAL_FN
struct Node{R z0,z,z2,inc;};
using Grid=std::vector<Node>;
Grid mesh(int n){
 Grid t;R u=0;
 for(int i=1;i<=n*6;++i){
  R z=tanh(R(i)/n);
  t.push_back({lower(u),upper(z),upper(sq(z)),upper((exp(2*R(i)/n)-1)/2)});
  u=z;
 }
 return t;
}
// For m>=64, use the mass-free potential without the angular and Hardy bonuses.
// Capacities grow at least linearly, whereas asinh(cost) is sublinear.
bool action(const Grid& grid,int m,R x,R y,R k,R g,R drop,R cost0,R a,R limit,int j){
 R h=min_up(limit,y+drop), T=sqrt(a*y*(1-a*y));
 R D=m*sqrt(1-(1-k)*a*a*y*y);
 R bonusL=D;
 if(j>m){
  // Real-axis minimax, then the vertical continuation in one parity block.
  // Width uses the uniform neutral cap from the j=0 pass.
  R width=2*a*a*m*y*R(".0022");
  bonusL=j*(j+1)-m*m-(m-D)*(2*(j-m)+1)-((j-m)/2+1)*width;
 }
 R B=lower(sq(1-a*y)+(m==64?R(0):(bonusL+R(1)/4)/(m*m)));
 R theta=lower(k*B/(B+k*limit*limit));
 R cost1=asinh((1-theta)*m*y/(2*g));
 R left=lower(B+k*x*x-a*drop);
 if(!(left>0))return false;
 R S=0,Sr=0,Q=0,raw=0,bonus=0;
 bool paired=true;
 R dt=R(6)/static_cast<long>(grid.size());
 for(const auto &[z0,z,z2,I]:grid){
  R U=T+(T-x)*I;
  auto loss=[&](R u){return sq(u+T)*z2-k*u*u;};
  R pay=hi(loss(x),loss(U));
  if(k>z2){
   R vertex=T*z2/(k-z2);
   if(!(vertex<x||vertex>U))pay=hi(pay,k*T*vertex);
  }else if(!(z2>k)&&!(T*z2+(z2-k)*U>0))return false;
  R pos=lower(B-pay);
  R mixed=h*a*(1-a*x)*sq(2+(1-x/T)*I)*z;
  R reserve=lo(left,pos-(a*drop+mixed)*exp(-Sr));
  if(!(reserve>0))paired=false;
  R step=2*m*dt,base=0;
  if(paired){
   base=lower(step*sqrt(reserve));
   S=lower(S+base);Sr=lower(Sr+base*(1+z0));
  }else if(!(raw>0))break;
  // Once w<0, y moves below sigma. Retain the extra positive product.
  R gain=0;
  if(raw>0 && m!=64){
   R fac=4;
   if(T>x)fac=max_down(fac,2+x/((T-x)*(1+I)));
   gain=lower(2*g*sinh(raw)/m*(2*x*z0*fac+x*(1-y)));
  }
  if(!(pos+gain>0))break;
  R inc=lower(step*(1+z0)*sqrt(pos+gain));
  if(raw>0)bonus=lower(bonus+inc-(paired?base*(1+z0):R(0)));
  Q=lower(Q+inc);
  raw=lo(Q,2*S-cost0+bonus);
  if(raw>cost1)return true;
 }
 return false;
}
// Rotated-ray log ramp. For X>=2, -Re C0 >= -L sigma^2.
R ramp(R sigma,R G,R L){
 if(!(sigma>0 && G*10<sigma))return 0;
 R e=G/sigma, end=R(2)/(3*e), start=end/3;
 if(!(start>2))return 0;
 R loss=L+8*e/start+4*sq(e/start)+(1+4/sq(start))/sq(sigma*log(3));
 R v=lower((2*(1-e*e)-2*e*end)*start/loss);
 if(!(v>2*e))return 0;
 return lower(1-2*e/v);
}
bool prove(const Grid& grid,int m,R x,R y,R goal,R a=1,int j=0){
 R limit=a/(1+a*a),gap=limit-x;
 auto full=[&](R g,R k){return action(grid,m,x,y,k,g,gap,asinh(m*gap/(2*g)),a,limit,j);};
 if(full(goal,0))return true;
 if(m==64)return false;
 R L=hi(0,4+2/y-(1+R(1)/m)/(y*y));
 // Bootstrap a coarse cap and then separate small and large horizon deficits.
 R top=goal;
 do{top=top*2;}while(top<R(m)/4&&!full(top,0));
 if(!(top<R(m)/4))top=R(m)/4;
 for(int branch:{0,1}){
  R G=top;
  for(;;){
   bool last=!(G/2>goal); R g=last?goal:G/2;
   R k=ramp(m*x,G,L);
   if(branch && x>0 && G*2<m*x){
    // D >= A_p * 2 gamma. For L=0 a constant vertical multiplier suffices.
    R v=lo(R(1)/2,1);
    if(!(L>0))k=max_down(k,1-2*G/(m*x));
    else{
     R d=min_up(2,1/x-2);
     if(d>0)v=lo(v,4*g/(L*m*y*d));
     v=lo(v,sqrt(8*g/(m*y))/L);
     k=max_down(k,1-2*G/(v*m*x));
    }
   }
   R drop=branch?gap:min_up(gap,2*G/m);
   R cost=asinh(m*gap/(2*g));
   if(!branch)cost=min_up(cost,asinh(1));
   if(!action(grid,m,x,y,lo(1,k),g,drop,cost,a,limit,j))return false;
   if(last)break;
   G=g;
  }
 }
 return true;
}
}
