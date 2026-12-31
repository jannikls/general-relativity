#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <map>
#include <vector>
#include <string>
using namespace std;
int prec;
struct R{
 arb_t v;
 R(long n=0){arb_init(v);arb_set_si(v,n);}
 R(const R& b){arb_init(v);arb_set(v,b.v);}
 R& operator=(const R& b){arb_set(v,b.v);return *this;}
 ~R(){arb_clear(v);}
};
R dec(const char*s){R x;int q=arb_set_str(x.v,s,prec);assert(q==0);return x;}
#define F(op,name) R operator op(const R&a,const R&b){R c;arb_##name(c.v,a.v,b.v,prec);return c;}
F(+,add) F(-,sub) F(*,mul) F(/,div)
#undef F
#define H(name) R name(const R&a){R c;arb_##name(c.v,a.v,prec);return c;}
H(exp) H(log) H(sqrt) H(cos_pi) H(atanh) H(acosh)
R pow(const R&a,int n){R c;assert(n>=0);arb_pow_ui(c.v,a.v,n,prec);return c;}
bool lt(const R&a,const R&b){return arb_lt(a.v,b.v);}
void show(const char*s,R x){printf("%s ",s);arb_printn(x.v,22,0);puts("");}
R sq(R x){return x*x;}
R I(int n,R b){R a;arb_hypgeom_bessel_i(a.v,R(n).v,b.v,prec);return a;}
R c2(R b){return 2*I(1,b)/b;}
R u(R b){return I(2,b)/I(1,b);}
R rho(R b){return c2(2*b)/sq(c2(b));}
R err(R x){R y;arb_add_error(y.v,x.v);return y;}
using Key=pair<int,int>;
using Poly=map<Key,long>;
Poly mul(const Poly&a,const Poly&b){
 Poly c;for(auto [k,x]:a)for(auto [j,y]:b)c[{k.first+j.first,k.second+j.second}]+=x*y;return c;
}
struct Z{R a,b;};
Z operator+(Z x,Z y){return {x.a+y.a,x.b+y.b};}
Z operator-(Z x,Z y){return {x.a-y.a,x.b-y.b};}
Z operator*(Z x,Z y){return {x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a};}
Z root(int i){i=(i%3+3)%3;return i==0?Z{1,0}:Z{R(-1)/2,(i==1?1:-1)*sqrt(R(3))/2};}
R tri(int p,int q){
 R h;arb_const_pi(h.v,prec);h=2*h/3;
 auto F=[&](int n){return n?(root(n)-Z{1,0})*Z{0,R(-1)/(n*h)}:Z{1,0};};
 if(!q)swap(p,q);
 Z t=q?(root(q)*F(p-q)-F(p))*Z{0,R(-1)/(q*h)}:Z{R(1)/2,0};
 return ((root(q)+root(p)+root(p+q))*t).a*2/9;
}
R C[71],M[17];
void moments(){
 Poly a{{{1,0},1},{{0,1},1},{{-1,-1},1},{{-1,0},1},{{0,-1},1},{{1,1},1}};
 Poly p{{{0,0},1}};
 for(auto [i,j]:vector<Key>{{1,-1},{2,1},{1,2}})p=mul(p,Poly{{{0,0},2},{{i,j},-1},{{-i,-j},-1}});
 R d=6;map<Key,R>memo;
 for(int k=0;k<=16;k++){
  C[k]=p[{0,0}]/d;
  for(auto [l,v]:p){if(!memo.count(l))memo[l]=tri(l.first,l.second);M[k]=M[k]+3*v*memo[l]/d;}
  p=mul(p,a);d=d*6;
 }
 assert(arb_contains_si(M[0].v,1));show("min moment",M[1]);show("min squared",M[2]);
 // Pieri walk in 3 + bar 3
 Poly dummy;map<Key,R>v;v[{0,0}]=1;
 for(int i=0;i<=70;i++){
  if(i<=16)assert(arb_overlaps(v[{0,0}].v,C[i].v));
  C[i]=v[{0,0}];map<Key,R>w;
  for(auto [k,b]:v)for(auto [s,t]:vector<Key>{{1,0},{-1,1},{0,-1},{0,1},{1,-1},{-1,0}}){
   Key l{k.first+s,k.second+t};if(l.first>=0&&l.second>=0)w[l]=w[l]+b/6;
  }v.swap(w);
 }
}
R c3(R b,int deriv=0){
 R a=0,v=1;for(int n=0;n<=69;n++){a=a+v*C[n+deriv];v=v*b/(n+1);}
 assert(lt(sq(b),64));return a+err(2*v);
}
R act(R b,bool second){
 R v=1,a=0;
 for(int n=1;n<=16;n++){
  if(!second)a=a+v*(C[n]-M[n])/n;
  if(second&&n>=2)a=a+v*(C[n]*((1<<n)-2*(n%2?-1:1))+M[n]*((1<<n)+2*(n%2?-1:1))/3)/n;
  if(n>=(second?2:1))v=v*b/n;else v=v/n;
 }
 return a+err((second?8:4)*v*(1<<17));
}
// Singlet trace of k positive and d-k negative Poisson kernels, Chebyshev quadrature.
R black(int d,int k,R x){
 assert(lt(x,dec("0.11")));
 // Keep total degree <= 62. At degree >=63 use positive coefficients at 1/2.
 R ans=0;
 for(int j=1;j<=32;j++){
  R y=cos_pi(R(j)/33);
  R p=(1-x*x)/sq(1-2*x*y+x*x),m=(1-x*x)/sq(1+2*x*y+x*x);
  ans=ans+2*(1-y*y)/33*pow(p,k)*pow(m,d-k);
 }
 return ans+err(2*pow(R(12),d)*pow(2*x,63));
}
R z2den(R b){
 R a=u(b),x=a*a;R g[7];for(int i=0;i<=6;i++)g[i]=black(6,i,x);
 R k=0;
 for(int w=0;w<16;w++)for(int s=0;s<8;s++){
  R h=1;
  for(int i:{0,3,5,6}){int j=0;for(int d=0;d<3;d++){
   int t=(w>>((i^(1<<d))>>1))&1;j+=t+(t^((s>>d)&1));}
   h=h*g[j];
  }k=k+h/128;
 }
 R t=u(4*b),p=1/(1-pow(t,4));
 R G=pow(rho(b),24)*pow(rho(2*b),8)*p*sq(black(4,4,sq(u(2*b))));
 show("black excess",k-1);show("G",G);
 return 1+G*(k-1+2*pow(a,4))+12*pow(a,4);
}
R z3den(R b){
 R p=3*b;
 // sum u^4 <= (sum d^2 u^2 / 9)^2
 R tor=1+sq((c3(2*p)/sq(c3(p))-1)/9);
 return pow(c3(p),32)*pow(tor,24)/pow(c3(b),96);
}
R walk(int n,R t,int g){
 R s=0;vector<R>v;
 for(int i=0;i<=n/2;i++)v.push_back(cos_pi(R(2*i)/n));
 for(int i=0;i<=n/2;i++)for(int j=0;j<=i;j++){
  int mult=(i==j?1:2)*(i==0||i==n/2?1:2)*(j==0||j==n/2?1:2);
  R m=acosh((1+5*t*t)/(2*t)-v[i]-v[j]);
  R y=exp(-n*m);
  s=s+mult*(g==2?4*atanh(y):R(0)-log(1-y));
 }
 return s;
}
R su3(R b,R&k){
 R a=act(b,0),v=act(b,1),lo=act(R(0),0);
 show("A mean",a);show("A square",v);show("A mean at zero",lo);
 // bound for every b'<=b by convexity, tangent at 0
 R m=dec("0.21255"),V=dec("0.1145"),r=dec("0.0585");
 assert(lt(a,m)&&lt(lo,m)&&lt(v,V)&&lt(act(0,1),V)&&lt(dec("0.210"),lo)&&lt(M[2],C[2]));
 assert(lt(c3(b,1)/b,r)&&lt(V,36*r*r));
 R f=c3(4*b),sd2=c3(8*b)/sq(f)-1;
 R eta=b*sd2/18;
 show("variance cap",sd2);show("internal penalty",eta);
 for(int j=1;j<=4;j++){
  R y=c3(j*b),y2=c3(2*j*b);
  assert(lt(4*y+2*(y2-4*y+3),6));
  if(j<4)assert(lt((6-j)*(y2/sq(y)-1),2*sd2));
 }
 R W=V-sq(dec("0.210")),U=W-R(1)/18;
 // B is the centered absolute Fourier operator. Bound its normalized
 // fundamental coefficient after squaring the convolution kernel.
 R J=sq(18*r)*C[3]+36*r*sqrt(C[4]*U)+U;
 R residual=c3(8*b)-2*f+1-8*b*c3(4*b,1)+sq(4*b)/18;
 R p=m,d=r+sqrt(J*sd2+(W-J)*residual);
 show("J",J);assert(lt(J,W));
 R T=(p+d+sqrt(sq(p-d)+4*m*r*sd2))/2;
 k=V*(1+sd2)/sq(T);return b*T*exp(eta);
}
void drift(int g,R b){
 printf("group %d\n",g);show("beta",b);
 R k=1,t=g==2?2*(b/4)/(1+sqrt(1-20*sq(b/4)*2/3)):su3(b,k);
 show("t",t);show("k",k);assert(lt(t,R(1)/5));
 R den=g==2?z2den(b):z3den(b);
 show("den",den);
 R F=g==2?u(b):b/18;assert(lt(c3(b)-1,b/12));
 R m=g==2?1+3*pow(I(3,6*b)/I(1,6*b),3):1+8*pow(sqrt((c3(12*b)-2*c3(6*b)+1-12*b*c3(6*b,1)+sq(6*b)/18)/8),3);
 show("F",F);show("moment",m);
 R mass=acosh((1+5*t*t)/(2*t)-2);
 show("walk mass",mass);
 for(int L=2;L<=24;L++){
  int n=2*L;
  R B=k*walk(n,t,g);
  R small=L==2?4*(g-1)*pow(F,4)/den:pow(F,L*L)/(pow(dec("2.01"),L)*pow(m,L-1)*g*g/(g-1));
  R q=(g-1)*pow(B,n);
  R rat=q/(1-q)/small;
  printf("L %d ",L);show("ratio",rat);
  assert(lt(q,dec(".005"))&&lt(q,dec(".795")*small));
 }
 // all L>=24: B <= 2*k*c*n^2*exp(-mass*n) <= exp(-gamma*n)
 R gamma=mass-log(2*k*(g==2?4:1)*48*48)/48;
 show("gamma",gamma);
 R J=exp(-4*gamma)/F*exp(log(dec("2.01")*m*g*g)/24);
 show("tail root",J);
 assert(lt(J,dec(".5"))&&lt(dec(".6"),gamma)&&lt(R(1),k+dec(".01")));
 assert(lt(exp(-48*mass),R(1)/2)&&lt(F,dec(".2"))&&lt(m,2));
 for(const char *v:{".25",".50",".80","1.01508","1.016"}){
  R x=dec(v);printf("probe %d %s %s\n",g,v,lt(b,x)?"outside":"inside");
  if(g==2){if(lt(20*sq(x/4)*2/3,1))show("trial walk t",2*(x/4)/(1+sqrt(1-20*sq(x/4)*2/3)));
   else puts("no real resummation");}
  if(g==3){show("trial activation mean",act(x,0));show("trial activation square",act(x,1));}
 }
}
int main(int argc,char**argv){
 setbuf(stdout,nullptr);prec=atoi(argv[1]);assert(prec==256||prec==512);printf("precision %d\n",prec);moments();
 R r=exp(dec("-3.57")),x=dec(".0305"),c=dec("1.162");
 show("radius",r);show("defect",2*log(1+r)-log(1+r*r));
 R B=(1+x)/(1-x)*((1+x*x)*(1-x/2+x*x/3)-x*log(x));
 show("derivative",B);show("side ceiling",r*exp(3*c/44));
 assert(lt(B,c)&&lt(r*exp(3*c/44),x)&&lt(3*c*45/44,dec("3.57")));
 drift(2,dec(argv[2]));drift(3,dec(argv[3]));
}
