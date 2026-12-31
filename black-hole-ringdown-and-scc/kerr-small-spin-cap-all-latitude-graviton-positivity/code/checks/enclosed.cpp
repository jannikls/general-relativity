// SignedBounds standalone directed version. Inputs are freshly generated same-host 256-bit products.
#include <algorithm>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <cmath>
#include <mpfr.h>
#include <unordered_map>
#include <limits>
#include <fstream>
#include <thread>
#include <atomic>
using namespace std;
#define test(b) do{if(!(b)){fprintf(stderr,"%d failed %s\n",__LINE__,#b);abort();}}while(0)
static_assert(numeric_limits<double>::is_iec559);
constexpr double unit=0x1p-32,tiny=1e-11;
const int alpha[20]={62000,23000,7500,2250,580,120,26,52,84,120,154,188,222,256,295,330,370,415,470,545};
const double eta[20]={5.8,4.7,4,3.5,3.2,2.9,2.9,3,3.2,3.5,5.4,9.4,16.4,29,50,88,155,274,480,850};
vector<int64_t> read_binary(const char* name,int n){
 ifstream f(name,ios::binary);vector<int64_t> buf(n);
 f.read((char*)buf.data(),8*n);test(bool(f)&&f.peek()==EOF);return buf;
}
const auto G=read_binary("grid256",208*144*400),A=read_binary("finite256",1300*4011);
int rate[11616];
double dn(double a){return nextafter(a,-INFINITY);}
double up(double a){return nextafter(a,INFINITY);}
struct Span{
 double a,b;
 Span(double x):a(x),b(x){test(isfinite(x));}
 Span(double x,double y):a(x),b(y){test(isfinite(x)&&isfinite(y)&&x<=y);}
 double near()const{return max({0.,a,-b});}
 double far()const{return max(-a,b);}
};
Span operator+(Span x,Span y){return {dn(x.a+y.a),up(x.b+y.b)};}
Span operator-(Span x,Span y){return {dn(x.a-y.b),up(x.b-y.a)};}
Span operator*(Span x,Span y){
 double e=x.a*y.a,f=x.b*y.a,g=x.a*y.b,h=x.b*y.b;
 return {dn(min({e,f,g,h})),up(max({e,f,g,h}))};
}
Span operator/(Span x,Span y){test(y.a>0);return x*Span(dn(1/y.b),up(1/y.a));}
Span root(Span x){return {dn(sqrt(max(0.,x.a))),up(sqrt(max(0.,x.b)))};}
Span square(Span x){return {dn(x.near()*x.near()),up(x.far()*x.far())};}
// Exact dyadics, rational endpoints, and directed enclosures of decimal literals.
Span q(int a,int b){return Span(a)/b;}
Span literal(double x){return {dn(x),up(x)};}
const Span pi=literal(3.141592653589793);
using Op=int(*)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
double fn(double arg,Op f,mpfr_rnd_t mode){
 mpfr_t z;mpfr_init2(z,75);mpfr_set_d(z,arg,MPFR_RNDN);
 f(z,z,mode);double ans=mpfr_get_d(z,mode);mpfr_clear(z);return ans;
}
double cube(double x,mpfr_rnd_t mode){
 static thread_local unordered_map<double,double> memo[2];auto& tab=memo[mode==MPFR_RNDU];
 auto r=tab.find(x);if(r!=tab.end())return r->second;
 return tab[x]=fn(x,mpfr_cbrt,mode);
}
struct Ind{int l,h;};
Ind cover(Span x,int n){test(x.far()<1e9);return {clamp((int)floor(x.a-tiny),0,n-1),clamp((int)floor(x.b+tiny),0,n-1)};}
struct Axis{
 vector<double> knots;
 Axis(int n,double m,double b){for(int i=1;i<n;i++){
     auto z=pi*i/n;
     Span c(fn(z.b,mpfr_cos,MPFR_RNDD),fn(z.a,mpfr_cos,MPFR_RNDU));
     auto y=m-b*c;test(y.b-y.a<1e-12);knots.push_back(y.a);
   }}
 int pos(double x)const{return lower_bound(knots.begin(),knots.end(),x)-knots.begin();}
 Ind span(Span x)const{return {pos(dn(x.a-tiny)),pos(up(x.b+tiny))};}
};
const Axis PX(208,4,4),TX(144,0,1.5),EX(400,8,20);
struct Factors{double lower,upper,hot;};
Factors factors(double a){
 if(a<1e-12){auto h=Span(1)/(2*pi);return {dn(h.a-1e-10),h.b,h.b};}
 auto z=pi*a;
 auto f=Span(a)/(2*Span(fn(z.a,mpfr_sinh,MPFR_RNDD),fn(z.b,mpfr_sinh,MPFR_RNDU)));
 auto h=Span(a)/fn((2*z).a,mpfr_expm1,MPFR_RNDD);
 return {f.a,f.b,h.b};
}
Factors cached(double a){
 static thread_local unordered_map<double,Factors> table;
 auto it=table.find(a);if(it!=table.end())return it->second;
 auto ans=factors(a);if(table.size()<5000)table.emplace(a,ans);return ans;
}
double discount(int v,int n){
 if(v<=0)return 1;
 static thread_local unordered_map<int,double> table;
 int key=1000*v+n;auto z=table.find(key);if(z!=table.end())return z->second;
 return table[key]=fn((q(-v,10000)*q(n,10)).b,mpfr_exp,MPFR_RNDU);
}
struct Cell{
 Span p,u,k,t,d;
 Ind pi_,ti_;
 double pos,neg,heat,bound,Y,edge;
 vector<pair<double,double>> seen;
 Cell(Span P,Span U,Span K,Span T,Span D):p(P),u(U),k(K),t(T),d(D),pi_(PX.span(P)),ti_(TX.span(T)){
   auto f=cached(T.near());pos=cached(T.far()).lower;neg=f.upper;heat=f.hot;
   // Any l works. Bisect the stationary point of the potential bound.
   double a=.001,b=100;
   for(int i=0;i<27;i++){
     double r=(a+b)*.5;
     if(r*r*(k.b+p.b*r)<4)a=r;else b=r;
   }
   test(.00091<a && a<100.1);Span l=a;Y=(8/l+2*l*k.b+square(l)*p.b+.000011).b;
   edge=bound=(root(2*l*p.a)-Y).a;
 }
 double radial(Span e)const{
   if(e.a<=-12+tiny||p.b>=8-tiny||t.far()>=1.5-tiny)return -heat;
   int64_t w=INT64_MAX;auto z=EX.span(e);
   for(int i=pi_.l;i<=pi_.h;i++)for(int j=ti_.l;j<=ti_.h;j++){
      int off=(i*144+j)*400;
      w=min(w,*min_element(G.begin()+off+z.l,G.begin()+off+z.h+1));
   }
   double cost=0;
   auto r=cover(e/2+6,20);
   for(int h=r.l;h<=r.h;h++){
      if(p.a<=.00185+tiny)cost=max(cost,(literal(9.2)*alpha[h]*literal(1.001e-16)/p.a+literal(.000012)).b);
      if(p.b>=.00185-tiny)cost=max(cost,(literal(9.2)*literal(eta[h])*literal(1.001e-10)/max(dn(.00185),p.a)+literal(1e-7)).b);
   }
   test(w!=INT64_MAX);return max(-heat,dn(min(5.,dn(dn(double(w)*unit)*(w<=0?neg:pos)))-cost));
 }
 double mass(double E,bool remove=true)const{
   double m=(literal(1.318)*root(Span(E)+Y)).b;
   double dist=d.near(),g=root(p).b,b=u.b;
   if(dist>1){
      double L=(dist-sqrt(max(0.,E+8*b)))/(3*b+sqrt(3*g*dist)+.001);
      if(L>0){
        test(L<1000);
        auto z=dist-1.000002*Span(L)*(2*Span(b)+Span(g)*L);
        auto w=.999998*square(z)-8*(Span(b)+1.000002*Span(g)*L)-E-.000002;
        if(z.a>0&&w.a>0){
          double r=min(100.,(root(w)*L).a);
          if(r>0)m=(Span(m)/square(fn(r,mpfr_cosh,MPFR_RNDD))).b;
        }
      }
   }
   if(remove)for(auto [top,floor]:seen)if(top<E)m=up(m-floor);
   return max(0.,m);
 }
 // Intersect geometric ranges and take a union over slab records.
 double levels(bool credit){
   double low=cube(p.a,MPFR_RNDD),high=cube(p.b,MPFR_RNDU);
   Span s(max(low,root(k).a),max(high,root(k).b));
   struct Piece{Ind rows;Span left,right;};
   vector<Piece> choices;
   if(k.a<=square(high).b){
     Span z(low,high),c=k/square(z);
     if(c.a<=-7+tiny)return 0;
     choices.push_back({cover(100*c+700,800),-1*u/z,u/z});
   }
   if(k.b>=square(low).a){
     Span z=root(k);
     if(z.a<=tiny)return 0;
     auto r=cover(500*root(p/z)/z,500);
     choices.push_back({{800+r.l,800+r.h},-1*d*root(z)/(z+u),(z+u)*root(z/p)});
   }
   test(!choices.empty());
   int n=choices.back().rows.h<800?5:2;
   double tail=1e100,total=0;
   for(int j=0;j<n;j++){
     double a=1e100,b=-a,lo=1e100,hi=0;
     for(auto w:choices){
       double lc=0,hc=0;
       for(auto site:{w.left,w.right}){
         Span shift=50*site+Span(199.9499,200.0501);
         auto range=cover(shift,400);
         double m=shift.a<=0||shift.b>=400?0:1e100,M=0;
         for(int i=w.rows.l;i<=w.rows.h;i++){
           const int64_t* row=&A[4011*i];
           tail=min(tail,unit*row[(n==2&&i<800)?1604:4010]);
           const int64_t* h=row+802*j;
           a=min(a,unit*h[0]);b=max(b,unit*h[1]);
           m=min(m,unit*(*min_element(h+2+range.l,h+3+range.h)));
           M=max(M,unit*(*max_element(h+402+range.l,h+403+range.h)));
         }
         lc=dn(lc+m);hc=up(hc+M);
       }
       lo=min(lo,lc);hi=max(hi,hc);
     }
     Span E=s*Span(a,b);
     if(E.a>28)continue;
     double height=radial({min(E.a,28.),min(E.b,28.)});
     double m=max(0.,(root(s)*lo).a);
     if(height<0)total=(Span(total)+Span(height)*min((root(s)*hi).b,mass(min(E.b,28.),false))*1.000002).a;
     else if(credit&&E.b<28)total=(Span(total)+Span(height)*m*.999998).a;
     if(E.b<28)seen.emplace_back(E.b,m);
   }
   edge=max(bound,(s*tail).a);return total;
 }
 double value(bool credit){
   double net=0;
   if(bound<=28){
     net=levels(credit);
     double price=0,right=28;
     for(double bottom:{26.,24.,22.,20.,18.,16.,14.,12.,10.,9.,8.,7.,6.,5.,4.5,4.,3.5,3.,2.5,2.,1.5,1.,.5,0.,-1000.}){
       if(edge>right)break;
       double loss=-radial({max(edge,bottom),right});
       if(loss>price){net=(net-(Span(loss)-price)*mass(right)*1.000002).a;price=loss;}
       right=bottom;
     }
   }
   double price=0;int right=550;
   for(int v:{400,310,260,220,190,170,155,140,130,120,115,110,105,100,96,92}){
     Span hi=q(right,10);double E=(hi*root(hi)).b;
     if(bound>E)break;
     Span M(q(v,10).a,hi.b),rho=p/root(M);
     if(rho.a<3.3+tiny){
        auto x=cover(40*rho,132),y=cover(100*t/M+44,88);
        int q=INT32_MAX;
        for(int i=x.l;i<=x.h;i++)for(int j=y.l;j<=y.h;j++)q=min(q,rate[i*88+j]);
        test(q!=INT32_MAX);double loss=q<0?heat:min(heat,up(neg*discount(q,v)));
        if(loss>price){net=(net-(Span(loss)-price)*mass(E)*1.000002).a;price=loss;}
     }
     right=v;
   }
   test(isfinite(net));return net;
 }
};
struct Row{int kind,a,b;};
struct Bin{Span a,b;Span range()const{return {a.a,b.b};}};
vector<Bin> mesh(initializer_list<pair<int,int>> recipe){
 int a=0;
 vector<Bin> result;
 for(auto [b,n]:recipe){
    auto pt=[&](int i){return q((n-i)*a+i*b,n*1000);};
    for(int j=0;j<n;j++)result.push_back({pt(j),pt(j+1)});
    a=b;
 }
 return result;
}
void audit(Row row){
 auto [chart,x0,x1]=row;
 Span xl=q(chart==2?max(1,x0):x0,1000),x(xl.a,q(x1,1000).b);
 auto w=chart==0?mesh({{20,0},{500,32},{6000,275},{8200,55},{11000,35},{24000,65}}):
     mesh({{chart==1?5:100,0},{200,chart==1?20:10},{2000,180},{4000,25},{12000,40}});
 auto v=chart<2?mesh({{-4000,0},{-1500,50},{1500,200},{4000,50}}):
     mesh({{-60000,0},{-12000,60},{-5000,35},{5000,128},{12000,35},{60000,60}});
 double sum=0;
 auto prim=[chart](Span b){return chart==2?square(b)*b/3:q(2,5)*square(b)*root(b);};
 for(auto h:w){
   auto y=h.range();Span p=chart?y*square(x):y,u=chart?y:x*p;
   Span wt=prim(h.b)-prim(h.a);if(chart==1)wt=wt/x;
   for(auto j:v){
     auto z=j.range();Span k=chart==2?square(u)-root(p)*z:z-square(p)/4;
     Span d=chart==2?z:(square(u)-k)/root(p);
     Span t=chart==2?k+square(p)/4:z;
     if(t.near()>4||(chart==1&&d.near()>60))continue;
     bool credit=chart==0||(chart==1?d.far()<60:t.far()<4);
     Cell c(p,u,k,t,d);
     double amt=c.value(credit);
     Span scale=chart==2?Span(.99939,1.00061):Span(.999996,1.000004);
     sum=(sum+wt*amt*(j.b-j.a)*scale).a;
   }
 }
 auto cost=q(chart==0?70:chart==1?1250:2000,1000000);
 Span m=1+square(xl);
 double lower=((sum/(2*square(pi))-cost)*(chart==0?m*root(m):Span(1))).a;
 double out=std::floor(dn(lower*1e12));
 printf("region %d left %d right %d net12 %.0f\n",chart,x0,x1,out);
 test(out>=(chart==0?11327000000.:chart==1?8677000000.:33164000000.));
}
int main(){
 setbuf(stdout,nullptr);ifstream file("ratesK256");for(int& q:rate)test(bool(file>>q));
 printf("grid larger than exact conversion %ld\n",long(count_if(G.begin(),G.end(),[](int64_t z){return z<=-(1LL<<53)||z>=(1LL<<53);})));
 for(auto &z:A)test(z>-(1LL<<53)&&z<(1LL<<53));
 for(auto v:rate)test(-6275<=v&&v<=23627);
 vector<Row> tasks;
 for(int i=0;i<3600;){int k=i<200?20:i<1000?50:100;tasks.push_back({0,i,i+k});i+=k;}
 for(int j=100;j<530;j+=20)tasks.push_back({1,j,min(j+20,530)});
 for(int j=0;j<100;j+=10)tasks.push_back({2,j,j+10});
 atomic<int> index{0};
 auto worker=[&]{for(;;){unsigned j=index.fetch_add(1);if(j>=tasks.size())return;audit(tasks[j]);}};
 thread other(worker);worker();other.join();puts("PASS 84 directed alternate rows");
}

