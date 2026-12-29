// Scalar estimates on a wider spin range.
// Regular horizon starts and overlapping Taylor charts, rotating m=0.
// q = dir * Delta * f_r, R = exp(-dir*z*X) f.
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using A=Arb;using Z=Acb;
namespace {
struct State{ Z f,q; };
struct Step {
  A x,h,U; int e,m;
  std::array<A,4> v{};
  Step(A a,A b,int dir,int first):x(a),h(b-a),e(first),m(0) {
    A B=A(63)/64,d=-4-B,L=1/(hull(A(0),A("0.000025"))+d*d-4*B-3);
    U=-dir*h/L;
    for(A root:{B,A(1),A(3),d}){
      if(arb_equal(x.v,root.v)){U=U/h;continue;}
      v[m++]=h/(root-x); U=U/(x-root);
    }
    require(m==4-e&&U>0,"chart");
    for(auto c:v)require(abs(c)<A(2)/5,"step");
  }
  State flow(State y,Z z,A s,Z lam,int N){
    // xi^e f' = U prod_i (1-v_i xi)^(-1) q;
    // q' = 2 z r^2 f' + |h| (s r^2 + 2 dir z r) f.
    Z k0=abs(h)*(s*x*x+lam)+2*h*x*z,k1=2*abs(h)*s*x*h+2*h*h*z,k2=abs(h)*s*h*h;
    Z t0=2*(x*x+hull(A(0),A("0.000025")))*z,t1=4*x*h*z,t2=2*h*h*z;
    Z f=y.f,q=y.q,f1,f2,d1,d2;
    std::array<Z,4> filter{};
    for(int n=1;n<=N;n++){
      Z w=e?Z(0):q;
      for(int i=0;i<m;i++)w=filter[i]=w+v[i]*filter[i];
      Z source=k0*f+k1*f1+k2*f2+t1*d1+t2*d2;
      q=(source+t0*U*w)/(Z(n)-e*U*t0);
      if(e)for(int i=0;i<m;i++)filter[i]=filter[i]+q;
      Z d=U*(w+e*q);
      d2=d1;d1=d;f2=f1;f1=f;f=d/n;
      y.f=y.f+f;y.q=y.q+q;
    }
    // D=sum (n |f_n|), Q=sum |q_n| for n>N.
    A a=e?A(0):abs(q),b=1;
    for(int i=0;i<m;i++){
      A r=abs(v[i]);
      a=(a+r*abs(filter[i]))/(1-r); b=b/(1-r);
    }
    a=a*U;b=b*U;  // D <= a + b Q
    A K=abs(k0)+abs(k1)+abs(k2);
    A S=K*abs(f)+(abs(k1)+abs(k2))*abs(f1)+abs(k2)*abs(f2)
          +(abs(t1)+abs(t2))*abs(d1)+abs(t2)*abs(d2);
    A T=abs(t0)+abs(t1)+abs(t2)+K/(N+1);
    A den=N+1-b*T;
    require(den>0,"tail");
    A Q=(S+T*a)/den;
    return {inflate(y.f,upper((a+b*Q)/(N+1))),inflate(y.q,upper(Q))};
  }
};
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
 Geometry(int spin):aa(hull(A(0),A("0.000025"))),L(1/(aa+d*d-4*b-3)),k(L*(1-b)*(3-b)*(b-d)/(2*(b*b+aa))){}
 A H(A x){return x*x+aa;}
 Pair shoot(int side,J z,J S,J lambda,int N){
   A r=side?3:1,o=side?d:b,t=side?1:3,g=side?b:d,dir=side?-1:1;
   A K=(t-o)/(t-r),D=K*(g-r)/(g-o),match=A(2);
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
struct Model{
 std::vector<Step> path[2];
 Model(){
   for(int i=1;i<2;i++){
     A x=i?3:1,y=A(2);
     int dir=i?-1:1;
     for(int j=0;j<64;j++){
       A dist=j?(x<2?x-1:3-x):(i?A(2):A(1)/64);
       A step=dist/4;
       A end=abs(y-x)>step?x+dir*step:y;
       path[i].emplace_back(x,end,dir,!j);
       x=end;
       if(arb_equal(x.v,y.v))break;
     }
     require(arb_equal(x.v,y.v),"path");
   }
 }
 State shoot(int i,Z z,A s,Z lam,int n){
   State y{1,0};
   for(auto &p:path[i])y=p.flow(y,z,s,lam,n);
   y.q=(i?-1:1)*(y.q-z*(A(4)+hull(A(0),A("0.000025")))*y.f);
   return y;
 }
 bool exclude(A g,A t,A s){
   Z z(g,t);
   Geometry gm(0);
   A delta=upper(A("0.000025")*(abs(s)+abs(z)*abs(z)));
   require(delta<A("0.000014"),"angular");
   Z lam=inflate(Z(0),delta);
   auto y=gm.shoot(0,J(z),J(s),J(lam),1600);
   auto x=shoot(1,z,s,lam,52);
   return (y.f.f*x.q-y.q.f*x.f).disjoint_from_zero();
 }
 int count(A g0,A g1,A t0,A t1,A s0,A s1,int depth=0){
   if(exclude(hull(g0,g1),hull(t0,t1),hull(s0,s1)))return 1;
   if(depth>32)throw std::runtime_error("unresolved "+g0.str()+" "+t0.str()+" "+s0.str());
   A dx=g1-g0,dy=t1-t0,ds=(s1-s0)/12;
   A g=g1,t=t1,s=s1,G=g0,T=t0,S=s0;
   if(ds>dx&&ds>dy)s=S=mid((s0+s1)/2);
   else if(dx>dy)g=G=mid((g0+g1)/2);
   else t=T=mid((t0+t1)/2);
   return count(g0,g,t0,t,s0,s,depth+1)+count(G,g1,T,t1,S,s1,depth+1);
 }
};
}
int main(int argc,char**argv){
 try{
   if(argc!=3)throw std::runtime_error("args");
   int i=std::stoi(argv[1]),n=std::stoi(argv[2]);
   auto result=parallel_for_deterministic(8,8,[&](size_t k){
     Precision bits(256);
     int j=8*i+int(k);
     Model gm;
     int m=gm.count(A(28)/10000,A(28)/10000,A(j)/(64*n),A(j+1)/(64*n),A(9)/1000,A(1)/2);
     flint_cleanup();return m;
   });
   std::cout<<i<<" "<<n;
   for(auto m:result)std::cout<<" "<<m;
   std::cout<<"\n";flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
