// New negative-part certificate. All bounds and branch decisions use Arb.
#include "jets.hpp"
#include <thread>
#include <atomic>
#include <sstream>
B sq(B a){return sqr(a);}
B rat(int i,int j){return B(i)/j;}

// Upper bound on the nonconstant mean square on |exp(ix+H)|=1/r.
// Inputs W,D,U,V bound |omega|, d, spin and the reciprocal scaling unit.
// T bounds |t|, L bounds |4 omega+t|, after the same optional scaling.
B variance(B W,B D,B U,B V,B T,B L,bool complexArgs=false){
 B f=D*W*(complexArgs?2*W+U:sqrt(4*sq(W)+sq(U))),g=sq(D*W)/4;
 if(complexArgs){T=T+U; L=L+U;}
 B p=sq(L)+sq(T)+2*sq(U)+sq(V)/2;
 auto cost=[&](int h){
  B z=sq(rat(h,100));
  return upper(sq(f)/z+sq(g)/sq(z)+sq(p+f+g)*z*(1+z)/powi(1-z,3));
 };
 B res=cost(7);
 if(complexArgs)for(int i:{2,4,10,14,20,30})res=small(res,cost(i));
 return res;
}
B growth(B C,B var){
 C=upper(C);
 B g=sqrt((sqrt(sq(C)+var)+C)/2);
 require(g>0);
 return upper(2*PI()*g);
}
struct Mode {
 int M,L;
 B m,l,s,j,h,A,B0,A1,b2,c2,delta;
 bool photon,ground;
 Mode(int mm,int ll):M(mm),L(ll),m(rat(M,2)),l(rat(L,2)),s(M%2?rat(1,2):B(1)),j(large(m,s)),h(l+rat(1,2)),photon(M%2==0),ground(L==max(M,2-M%2)){
  auto link=[&](B x)->B{
   if(has0(x-j))return B(0);
   return (sq(x)-sq(s))*(sq(x)-sq(m))/(sq(x)*(4*sq(x)-1));
  };
  A=s*m/(l*(l+1)); A1=s*m/((l+1)*(l+2));
  b2=link(l+1);c2=link(l+2);
  B0=sq(A)+b2+link(l);
  delta=ground?2*l+2:2*l;
 }
 B angular(B c){
  B w=c<s?2*s*c:sq(c+s)/2,b=large(w,h);
  B G=(sq(b)+sq(w))*(PI()/(2*b)+sqrt(sq(h)+w+b)/sq(b));
  if(m>s)G=small(G,(l*(l+1)+sq(c)+2*s*c)/(m-s));
  if(w<delta)G=small(G,sq(sqrt(h)+PI()*w/(sqrt((ground?24:12)*h)*(1-w/delta))));
  return upper(G);
 }
 // Compress to j>=ell, then split off the first coordinate.
 B floorE(B c){
  B a=l*(l+1)-2*s*c*A-sq(c)*B0,b=(l+1)*(l+2)-2*s*c-sq(c);
  B v=b2*(sq(2*s*c+sq(c)*(A+A1))+sq(sq(c))*c2);
  B E=large((a+b-sqrt(sq(a-b)+4*v))/2,l*(l+1)-2*s*c-sq(c));
  if(m>c+2*s){
   B p=sq(m)-sq(c),f=s*(m+c),r=sqrt((p+sqrt(sq(p)-4*sq(f)))/2);
   B k=l-m;
   E=large(E,sq(m)+sq(s)-sq(f/r)+k*(k+1)+(2*k+1)*r);
  }
  return lower(E);
 }
};
#include "direct.hpp"
struct Box {
 B z,d,k,J;
 Box(int n,int width):z(hull(rat(n,1000),rat(n+width,1000))){
  B q=rat(n+width,1000);d=1-2/(1+sq(q));k=(sq(z)-1)/4;J=(1+sq(q))/(16*sq(PI()));
 }
 B panel(Mode &r,B x,B y,int sign){
  B t=sign*hull(x,y),W=r.m*z/2+k*t,w=upper(W),X=PI()*(4*W+t);
  if(w<0||(r.photon&&upper(X)<0))return 0;
  require(w>0);
  B h=x>0?x/expm1(2*PI()*x):1/(2*PI());
  if(!r.photon)h=small(h,y/(1+exp(2*PI()*x)));
  B beta2=sq(r.h)-2*sq(r.s)-2*r.s*w-8*sq(w);
  if(beta2>rat(9,4)){
   B b=sqrt(lower(beta2)),D=d*w;
   B V=lower(sqrt(1-1/sq(b))*(2*b-1)/(2*b+1)*
      exp(PI()*lower(2*W+t)-D+2*b*(log(4*b/D)-1)));
   if(V>1){
    B q=exp(2*upper(X));
    h=h*small(1,(q+(r.photon?-1:1))/(q+V));
   }
  }
  B a=upper(h);
  if(a>decimal("1e-22") && r.M>0 && (!r.photon||lower(X)>0)){
   B C=7*sq(w)-r.floorE(w)-rat(1,4)+sq(d*w)/2;
   B g=growth(C,variance(w,d,r.s,1,y,bound(4*W+t)));
   B f= r.photon ? (x>0?x/(2*sinh(PI()*x)):1/(2*PI())) : y/(2*cosh(PI()*x));
   B X0=lower(X);
   B tr=f*(exp(g-X0)+exp(-X0))/(r.photon?-expm1(-2*X0):B(1));
   a=small(a,tr);
  }
  B fee=upper(a*(y-x)*r.angular(w)*J);require(arb_is_nonnegative(fee.x));return fee;
 }
 B adapt(Mode &r,B x,B y,int sign,int deep,int &leaves){
  B a=panel(r,x,y,sign);
  if(!deep||a<decimal("1e-13")){++leaves;return a;}
  B mid=(x+y)/2;
  B left=adapt(r,x,mid,sign,deep-1,leaves);
  return left+adapt(r,mid,y,sign,deep-1,leaves);
 }
};
string one(int M){
 int L0=max(M,2-M%2);
 int n=M<14?4:2,leaves=0;
 B direct;
 if(M>0 && M<=32)direct=sector(M);
 B top,first,others;
 for(int q=0;q<n;q++){
  Box box(1000+q*40/n,40/n);B a,b;
  for(int L=L0;L<360;L+=2){
   Mode mode(M,L);
   int depth=M<12?10:M<24?8:6;
   if(M>32 && L==M)continue;
   int start=L==M?3:0;
   B fee=box.adapt(mode,start,10,1,depth,leaves);
   if(M)fee=fee+box.adapt(mode,start,10,-1,depth,leaves);
   if(L==L0)a=fee;else b=b+fee;
  }
  first=large(first,a);others=large(others,b);top=large(top,a+b);
 }
 if(M>32){
  Mode mode(M,M);
  for(int q=0;q<10;q++){
   Box box(1000+q*4,4);
   B sum=box.adapt(mode,0,10,1,8,leaves);
   sum=sum+box.adapt(mode,0,10,-1,8,leaves);
   first=large(first,sum);
  }
  top=first+others;
 }
 ostringstream o;
 o<<"MODE "<<M<<" "<<L0<<" "<<n<<" "<<leaves<<" "<<upper(first).str(20)
   <<" "<<upper(others).str(20)<<" "<<upper(top).str(20)<<" "<<upper(direct).str(20);
 return o.str();
}
// Scale all frequencies by m, with U=V=1/60. No energy truncation above.
void infinite(){
 B worst=10;
 for(int i=1000;i<1040;i++){
  B z=hull(rat(i,1000),rat(i+1,1000)),d=upper(1-2/(1+sq(z)));
  for(int j=-12;j<12;j++){
   B y=hull(rat(j,100),rat(j+1,100)),w=z/2+(sq(z)-1)*y/4;
   B u=rat(1,60),c=upper(w);require(c<rat(53,100));
   B e=1-sq(u)*(1+c)/(1-c);
   B C=7*sq(c)-e+sq(d*c)/2;
   B g=growth(C,variance(c,d,u,u,bound(y),bound(4*w+y)));
   B x=lower(PI()*(4*w+y));require(x>5);
   B rate=lower(PI()*(4*w+(j>=0?2*y:B(0))))-g;
   worst=small(worst,rate);
  }
 }
 cout<<"STRIP 960 "<<lower(worst).str(20)<<endl;
 require(worst>rat(41,100));
}
int main(int argc,char**argv){
 require(argc==2);bits=atoi(argv[1]);require(bits==256||bits==512);
 cout<<"CAP "<<bits<<" FLINT "<<flint_version<<" workers 4"<<endl;
 infinite();
 atomic<int> idx{0};vector<string> lines(120);
 auto loop=[&](){for(int m;(m=idx++)<120;){
  try { lines[m]=one(m); }
  catch(exception &e){cerr<<"FAIL "<<m<<" "<<e.what()<<endl;throw;}
 }flint_cleanup();};
 vector<thread> team;for(int i=0;i<4;i++)team.emplace_back(loop);
 for(auto &t:team)t.join();
 for(auto &x:lines)cout<<x<<"\n";
 cout<<"END "<<bits<<endl;
}
