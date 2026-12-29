// R3 axisymmetric ground rectangle, adapted from R2 base.cpp.
// Regular horizon series for the small rectangle. All frequencies z=i omega.
#include <grproof/arb_core.hpp>
#include <iostream>
#include <sstream>
using namespace grproof;
using A=Arb;using Z=Acb;
namespace {
struct J{
 Z f,d;
 J(Z v=0,Z u=0):f(v),d(u){}
};
J operator+(J a,J b){return {a.f+b.f,a.d+b.d};}
J operator-(J a,J b){return {a.f-b.f,a.d-b.d};}
J operator*(J a,J b){return {a.f*b.f,a.d*b.f+a.f*b.d};}
J operator*(A a,J b){return {Z(a)*b.f,Z(a)*b.d};}
J operator/(J a,J b){Z v=a.f/b.f;return {v,(a.d-v*b.d)/b.f};}
A norm(J a){return abs(a.f)+abs(a.d)/256;}
J widen(J a,A e){e=upper(e);return {inflate(a.f,e),inflate(a.d,256*e)};}
struct Pair{J f,q;};
struct Geometry{
 A b=A(63)/64,d=-4-b,aa,L,k;
 Geometry(A w):aa(w),L(1/(aa+d*d-4*b-3)),k(L*(1-b)*(3-b)*(b-d)/(2*(b*b+aa))){}
 A H(A x){return x*x+aa;}
 Pair shoot(int side,J z,J S,J lambda,int N){
   A r=side?3:1,o=side?d:b,t=side?1:3,g=side?b:d,dir=side?-1:1;
   A K=(t-o)/(t-r),D=K*(g-r)/(g-o),match=A(3)/2;
   A x=K*(match-r)/(match-o),y=x/D,v=x/K,rho=(r-o)*v;
   require(x>0&&x<1&&D>1&&abs(v)<1,"chart");
   auto residue=[&](A h,A i,A j,A m){return 1/abs(L*(h-i)*(h-j)*(h-m));};
   A U0=residue(r,o,t,g),U1=residue(t,o,r,g),U2=residue(g,o,t,r);
   A T0=U0*H(r),T1=U1*H(t),T2=U2*H(g);
   // U and T regular parts in two cascaded geometric filters.
   A ua=U1*x-U2*y,ub=U2*y*(x-y);
   A ta=T1*x-T2*y,tb=T2*y*(x-y);
   J H0=abs(rho)*(r*r*S+lambda+2*dir*r*z);
   J H1=abs(rho)*rho*(2*r*S+2*dir*z);
   J H2=abs(rho)*rho*rho*S;
   J q,f(Z(1)),sum=f,flux,R,B;
   std::array<J,4> h{};
   J ind=2*T0*z;
   for(int n=1;n<=N;n++){
     B=R+y*B; R=q+x*R;
     J last;
     for(int j=0;j<4;j++){
       J old=h[j];
       h[j]=v*old+(j==0?f:j==1?h[0]:last);
       last=old;
     }
     q=(2*z*(ta*R+tb*B)+H0*h[1]+H1*h[2]+H2*h[3])/(J(Z(n))-ind);
     f=(A(1)/n)*(U0*q+ua*R+ub*B);
     sum=sum+f;flux=flux+q;
   }
   // Total absolute future forcing at zero future input. All l1 norms at the match point.
   A r0=(norm(q)+x*norm(R))/(1-x),b0=(norm(R)+r0+y*norm(B))/(1-y);
   A ur=1/(1-x),br=ur/(1-y);
   A a=1/(1-abs(v)),p0=a*(abs(v)*norm(h[0])+norm(f));
   A p1=a*(abs(v)*norm(h[1])+p0),p2=a*(abs(v)*norm(h[2])+norm(h[1])+p1);
   A p3=a*(abs(v)*norm(h[3])+norm(h[2])+p2);
   A W=norm(H0)*p1+norm(H1)*p2+norm(H2)*p3;
   A V=a*a*(norm(H0)+a*norm(H1)+a*a*norm(H2));
   A n=N+1,aa0=(abs(ua)*r0+abs(ub)*b0)/n,aa1=(U0+abs(ua)*ur+abs(ub)*br)/n;
   A den=n-norm(ind)-2*norm(z)*(abs(ta)*ur+abs(tb)*br)-V*aa1;
   require(den>0,"series contraction");
   A dq=(W+2*norm(z)*(abs(ta)*r0+abs(tb)*b0)+V*aa0)/den;
   J Y=widen(sum,aa0+aa1*dq);
   return {Y,dir*(widen(flux,dq)-H(match)*(z*Y))};
 }
 J F(J z,J s,J l,int N){
   auto p=shoot(0,z,s,l,N),c=shoot(1,z,s,l,N);
   return p.f*c.q-p.q*c.f;
 }
};
struct Box {A g0,g1,t0,t1,s0,s1;};
int verify(A w0,A w1,Box p,int depth=0){
  Geometry geom(hull(w0,w1));
  A g=hull(p.g0,p.g1),t=hull(p.t0,p.t1),s=hull(p.s0,p.s1);
  Z w(g,t);
  bool ok=false;
  int N=t<A(1)/64?550:680;
  try{
    auto lambda=[&](Z u,int mode){
      if(arb_is_zero(geom.aa.v))return J();
      A a=geom.aa,d=upper(a*(abs(s)+abs(u)*abs(u)));
      require(d<A(1)/100,"angular isolation");
      Z mean=Z(a*s/3)-Z(a*hull(2/(3*(1+a*geom.L)),A(2)/3))*u*u;
      Z value=inflate(mean,upper(d*d/(2-2*d)));
      A derivative=mode==1?4*a*abs(u):mode==2?2*a:A(0);
      return J(value,inflate(Z(0),upper(derivative)));
    };
    if(arb_le(p.t1.v,(A(1)/256).v)){
      auto F=geom.F(J(w,1),J(s),lambda(w,1),N);
      ok=F.d.re()>0;
      if(ok&&arb_is_zero(p.t0.v))ok=geom.F(J(g),J(s,1),lambda(Z(g),2),N).d.re()<0;
    }else{
      auto F=geom.F(J(w),J(s),lambda(w,0),N);
      ok=F.f.disjoint_from_zero();
    }
  }catch(const std::domain_error&){}
  if(ok)return 1;
  if(depth>44)throw std::runtime_error("unresolved "+g.str()+" "+t.str()+" "+s.str());
  A dx=p.g1-p.g0,dy=p.t1-p.t0,ds=p.s1-p.s0;
  A dw=(p.t1+A(".01"))*(w1-w0);
  if(dw>dx&&dw>dy&&dw>ds){
    A w=mid((w0+w1)/2);
    return verify(w0,w,p,depth+1)+verify(w,w1,p,depth+1);
  }
  Box q=p;
  if(ds>dx&&ds>dy)p.s1=q.s0=mid((p.s1+p.s0)/2);
  else if(dx>dy)p.g1=q.g0=mid((p.g1+p.g0)/2);
  else p.t1=q.t0=mid((p.t1+p.t0)/2);
  return verify(w0,w1,p,depth+1)+verify(w0,w1,q,depth+1);
}
}
int main(int argc,char**argv){
 try{
   if(argc!=4)throw std::runtime_error("args");
   int spin=std::stoi(argv[1]),i=std::stoi(argv[2]),n=std::stoi(argv[3]);
   auto result=parallel_for_deterministic(8,8,[&](size_t k){
     Precision bits(256);
     require(spin>=0 && spin<4 && n==16 && i>=0 && i<n,"input geometry");
     A a=0,r=A(1)/8-a;
     int j=8*i+int(k);
     int m=verify(A(spin)*A(".19")/4,A(spin+1)*A(".19")/4,{0,A(28)/10000,a+r*j/(8*n),a+r*(j+1)/(8*n),0,A(".00325")});
     flint_cleanup();return m;
   });
   std::cout<<spin<<" "<<i<<" "<<n;
   for(auto m:result)std::cout<<" "<<m;
   std::cout<<"\n";flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
