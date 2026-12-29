// Read-only ancestor spherical solver with the point-shooting include inlined.
#include <grproof/global_barrier.hpp>
#include <cstdio>
#include <iostream>
#include <array>
#include <vector>
namespace point {
using namespace std;
static long bits=768;
void require(bool ok,const char* why){if(!ok)throw runtime_error(why);}
struct B{
 arb_t a;
 B(long n=0){arb_init(a);arb_set_si(a,n);}
 B(const B& b){arb_init(a);arb_set(a,b.a);}
 B& operator=(const B& b){arb_set(a,b.a);return *this;}
 ~B(){arb_clear(a);}
 void show()const{arb_printn(a,14,0);puts("");}
};
B dec(const char*s){B t;require(!arb_set_str(t.a,s,bits),"decimal");return t;}
#define OP(sym,name) B operator sym(const B&x,const B&y){B z;arb_##name(z.a,x.a,y.a,bits);return z;}
OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
B ab(const B&x){B z;arb_abs(z.a,x.a);return z;}
B mid(const B&x){B z;arb_get_mid_arb(z.a,x.a);return z;}
B power(const B&x,unsigned n){B z;arb_pow_ui(z.a,x.a,n,bits);return z;}
bool pos(const B&x){return arb_is_positive(x.a);}
using P=array<B,11>;
P operator*(const P&x,const P&y){
 P z;
 for(int i=0;i<=10;i++)if(!arb_is_zero(x[i].a))
 for(int j=0;j<=10;j++)if(!arb_is_zero(y[j].a)){
   require(i+j<=10,"degree");arb_addmul(z[i+j].a,x[i].a,y[j].a,bits);}
 return z;
}
P operator+(const P&x,const P&y){P z;for(int j=0;j<=10;j++)z[j]=x[j]+y[j];return z;}
P cn(const B&x){return P{x};}
struct State{B y,v;};
// u = exp(-g r*) phi. Taylor coordinate t=(r-r0)/h.
State step(State in,B r0,B h,B m,B g,bool first,int N,bool positive){
 P r{r0,h}, r2=r*r,r3=r*r2;
 B b=m*m;
 P d=cn(2)+r3*cn(b), dd=d*d;
 P p=r2*(r+cn(-2))*dd;
 P q=(r*cn(2)+r3*cn(2*g))*dd*cn(h);
 P w=((cn(2)+r3*cn(b))*dd+r3*((cn(1)+r*cn(-1))*cn(24*b)+r3*(r+cn(-4))*cn(6*b*b)))*cn(-1*h*h);
 // coefficient of t^(n-2+first)
 int lo=first?1:2;
 B lead=p[first], lin=first?q[0]:B();
 {
   require(pos(lead)&&arb_is_nonnegative(lin.a),"leading");
   B sum;
   for(int j=1;j<=12;j++){
     B c;
     if(j+first<=10)c=ab(p[j+first]);
     if(j+first>=1&&j+first<=11)c=c+ab(q[j+first-1])/N;
     if(j+first>=2&&j+first<=12)c=c+ab(w[j+first-2])/(N*(N+1));
     sum=sum+c*power(3,j);
   }
   require(pos(lead-sum),"tail induction");
 }
 vector<B> a(N+1);a[0]=in.y;a[1]=in.v*h;
 B tmp,den;
 for(int n=lo;n<=N;n++){
   B sum;
   for(int j=1;j<=min(n,12);j++){
     int k=n-j,i=j+first;
     arb_zero(tmp.a);
     if(i<=10)arb_mul_si(tmp.a,p[i].a,k*(k-1),bits);
     if(i<=11)arb_addmul_si(tmp.a,q[i-1].a,k,bits);
     if(i>=2&&i<=12)arb_add(tmp.a,tmp.a,w[i-2].a,bits);
     arb_submul(sum.a,tmp.a,a[k].a,bits);
   }
   arb_mul_si(den.a,lead.a,n*(n-1),bits);
   arb_addmul_si(den.a,lin.a,n,bits);
   arb_div(a[n].a,sum.a,den.a,bits);
 }
 B y,v;
 for(int n=N;n>=0;n--){arb_add(y.a,y.a,a[n].a,bits);arb_addmul_si(v.a,a[n].a,n,bits);}
 {
   B e;
   for(int j=N-11;j<=N;j++)e=e+ab(a[j])/power(3,N-j);
   arb_add_error(y.a,e.a); B ev=e*(N+2);arb_add_error(v.a,ev.a);
   if(positive){
     // Horner enclosure on [0,1] with subdivision if needed.
     for(int count=1;;count*=2){
       require(count<=256,"solution positivity");
       bool ok=true;
       for(int l=0;l<count&&ok;l++){
         B t,z;B left=B(l)/count,right=B(l+1)/count;
         arb_union(t.a,left.a,right.a,bits);
         for(int n=N;n>=0;n--){arb_mul(z.a,z.a,t.a,bits);arb_add(z.a,z.a,a[n].a,bits);}
         ok=pos(z-e);
       }
       if(ok)break;
     }
   }
 }
 return {y,v/h};
}
void test(B m,B g,int R,bool upper){
 int n=315;
 B h=B(1)/32;
 State l=step({1,0},2,h,m,g,true,n,upper);
 B x=2+h;
 int steps=1;
 while(pos(R-x)){
   h=mid((x-2)/64);
   if(pos(h-6))h=6;
   if(pos(x+h-R))h=mid(R-x);
   require(pos(h),"forward mesh");
   l=step(l,x,h,m,g,false,n,upper);
   x=x+h;steps++;
 }
 require(pos(x-100),"tail start");
 B slope=(x-2)/x*l.v+g*l.y;
 printf("steps=%d sign=%c u and rescaled slope\n",steps,upper?'+':'-');l.y.show();slope.show();fflush(stdout);
 require(pos(l.y*(upper?1:-1))&&pos(slope*(upper?1:-1)),"exit");
}
void run(){

 B c=dec("0.4380802010169200825577995080706570949302812745095963339918245694"),d=dec("1e-55");
 test(c-d,0,180,false);test(c+d,0,180,true);
 B m=dec("0.1768508668636320212716963982506746032926969203847323492706571043617644"),
 g=dec("0.046153553068045324341237580983882566924928963280274105050988993802813172498526408086892607131439904404590911999812127419598947");
 B e=dec("1e-112");
 test(m,g-e,790,false);test(m,g+e,790,true);
 test(m+d,g-e,790,true);test(m-d,g-e,790,true);

}



}

namespace global {
using namespace grproof;
using namespace std;
// Taylor polynomial in a unit mass disk. e bounds the l1 norm of all omitted
// coefficients, also for the internal steps. c may independently range in a real interval.
constexpr int D=5;
struct Jet{
    array<Arb,D> a;
    Arb e;
    Jet(long n=0){a[0]=n;}
    explicit Jet(Arb b){a[0]=b;}
    Arb tail(int j=0)const{
        Arb t=e;
        for(int i=j;i<D;i++)t=t+abs(a[i]);
        return upper(t);
    }
    Arb lower_norm()const{return lower(abs(a[0])-tail(1));}
    Arb range()const{return inflate(a[0],tail(1));}
};
Jet operator+(const Jet&x,const Jet&y){
    Jet z;
    for(int i=0;i<D;i++)z.a[i]=x.a[i]+y.a[i];
    z.e=x.e+y.e;return z;
}
Jet operator-(const Jet&x,const Jet&y){
    Jet z;
    for(int i=0;i<D;i++)z.a[i]=x.a[i]-y.a[i];
    z.e=x.e+y.e;return z;
}
void addmul(Jet&z,const Jet&x,const Jet&y){
    for(int i=0;i<D;i++)if(!arb_is_zero(x.a[i].v)){
        for(int j=0;j<D-i;j++)arb_addmul(z.a[i+j].v,x.a[i].v,y.a[j].v,precision);
        if(i||!arb_is_zero(y.e.v))arb_addmul(z.e.v,abs(x.a[i]).v,y.tail(D-i).v,precision);
    }
    if(!arb_is_zero(x.e.v))arb_addmul(z.e.v,x.e.v,y.tail().v,precision);
}
Jet operator*(const Jet&x,const Jet&y){Jet z;addmul(z,x,y);return z;}
Jet operator*(const Jet&x,long k){
    Jet z;
    for(int i=0;i<D;i++)arb_mul_si(z.a[i].v,x.a[i].v,k,precision);
    arb_mul_si(z.e.v,x.e.v,std::abs(k),precision);return z;
}
Jet divj(Jet a,const Jet&b){
    Jet z;
    auto low=b.lower_norm();
    require(low>0,"jet denominator");
    for(int i=0;i<D;i++){
        z.a[i]=a.a[i]/b.a[0];
        for(int j=1;j<D-i;j++)arb_submul(a.a[i+j].v,z.a[i].v,b.a[j].v,precision);
        arb_addmul(a.e.v,abs(z.a[i]).v,b.tail(D-i).v,precision);
    }
    z.e=upper(a.e/low);
    return z;
}
using Poly=array<Jet,12>;
Poly operator*(const Poly&x,const Poly&y){
    Poly z;
    for(int i=0;i<12;i++)if(!arb_is_zero(x[i].tail().v))
    for(int j=0;j<12;j++)if(!arb_is_zero(y[j].tail().v)){
        require(i+j<12,"degree");addmul(z[i+j],x[i],y[j]);}
    return z;
}
Poly operator+(Poly x,const Poly&y){for(int i=0;i<12;i++)x[i]=x[i]+y[i];return x;}
Poly cn(Jet a){return {a};}
struct State{Jet u,v;};
bool step(State&Y,Arb r0,Arb h,Jet m,Arb c,bool first,int N,bool&positive){
    Poly r{Jet(r0),Jet(h)},r2=r*r,r3=r*r2;
    Jet b=m*m;
    Poly B=cn(2)+r3*cn(b),B2=B*B;
    Poly p=r2*(r+cn(-2))*B2;
    Poly q=(r*cn(2)+r3*cn(Jet(2*c)))*B2*cn(Jet(h));
    Poly w=(B*B2+r3*((cn(1)+r*cn(-1))*cn(b*24)+r3*(r+cn(-4))*cn(b*b*6)))*cn(Jet(-h*h));
    auto lead=p[first],lin=first?q[0]:Jet(0);
    Arb bound;
    for(int i=1;i<=13;i++){
        Arb t;
        if(i<12)t=p[i].tail();
        if(i<=12)t=t+q[i-1].tail()/N;
        if(i>=2)t=t+w[i-2].tail()/(N*(N+1));
        if(i>first)bound=bound+t*power(2,i-first);
    }
    if(!(lead.lower_norm()>bound && (!first || lin.lower_norm()>0)))return false;
    vector<Jet>a(N+1);a[0]=Y.u;a[1]=Y.v*Jet(h);
    for(int n=first?1:2;n<=N;n++){
        Jet t;
        for(int j=1;j<=min(n,10);j++){
            int i=j+first,k=n-j;
            Jet f=p[i]*(k*(k-1))+q[i-1]*k;
            if(i>=2)f=f+w[i-2];
            addmul(t,f,a[k]);
        }
        // p,q,w have degrees 9,9,9: w_9 couples at distance 11
        if(n>=11&&!first)addmul(t,w[9],a[n-11]);
        a[n]=divj(Jet(0)-t,lead*(n*(n-1))+lin*n);
    }
    Jet u,v;Arb err,slack;
    for(int i=N;i>=0;i--){
        u=u+a[i];v=v+a[i]*i;
        if(i>N-12)err=err+a[i].tail()/power(2,N-i);
        if(i)slack=slack+a[i].tail();
    }
    if(!(a[0].range()>slack+err)){
        Arb t=hull(Arb(0),1),z;
        for(int i=N;i>=0;i--)z=z*t+a[i].range();
        if(!(z>err))positive=false;
    }
    u.a[0]=inflate(u.a[0],err);v.a[0]=inflate(v.a[0],err*(N+2));
    // Tail bounds refer to the full l1 norm. To preserve analytic jets
    // use an error account covering each of the retained and omitted blocks.
    for(int i=1;i<D;i++){
        u.a[i]=inflate(u.a[i],err);v.a[i]=inflate(v.a[i],err*(N+2));
    }
    u.e=u.e+err;v.e=v.e+err*(N+2);
    Y={u,v*Jet(1/h)};return true;
}
const char*center="0.1768508668636320212716963982506746032926969203847323492706571043617644";
const char*growth="0.046153553068045324341237580983882566924928963280274105050988993802813172498526408086892607131439904404590911999812127419598947";
bool sweep(Arb a,Arb b,bool basin){
    Jet m((a+b)/2);m.a[1]=(b-a)/2;
    if(!(m.a[0]>8*m.a[1]))return false;
    Arb c=basin?inflate(Arb(growth),Arb("1e-48")):Arb(growth)-Arb("1e-112");
    State y{1,0};Arb r=2,h=Arb(1)/8;
    bool positive=true;
    for(int i=0;i<400;i++){
        if(r+h>40)h=40-r;
        while(!step(y,r,h,m,c,!i,basin?86:56,positive)){
            h=h/2;
            if(!(h>Arb("1e-5")))return false;
        }
        r=r+h;
        if(!positive&&!basin)return false;
        if(arb_equal_si(r.v,40))break;
        if(i%3==2)h=2*h;
    }
    require(arb_equal_si(r.v,40),"mesh");
    Jet slope=y.v*Jet(Arb(19)/20)+y.u*Jet(c);
    if(!basin){
        Arb k=a>Arb(".15")?Arb(".12"):Arb(0);
        require(k<Arb(".01")||Arb(".95")*(a*a-24/(a*a*power(Arb(40),5)))>k*k,"tail slope");
        return positive && y.u.range()>0 && (slope+y.u*Jet(k)).range()>0;
    }
    // Right logarithmic derivative k=-y_*/y, holomorphic for |mu-center|<=.009.
    // Backward Volterra contraction around .18 in a ball of radius .05.
    Arb u=Arb(1)/40,M=abs(m.a[0]),R=Arb(".009"),lo=power(M-R,2),hi=power(M+R,2);
    Arb V=abs(c*c+M*M-Arb(".0324"))+2*M*R+R*R+2*u*hi+2*power(u,3)
          +(24*power(u,5)*hi+6*u*u*hi*hi)/power(lo-2*power(u,3),2);
    require(lo>2*power(u,3)&&V+Arb(".0025")<Arb(".018"),"Riccati disk");
    // Restricted to half the jet disk, bound derivatives of the remainder.
    auto der=[](Jet f,int n){
        Arb t;
        for(int i=D-1;i>=n;i--)t=t*hull(Arb(-1)/2,Arb(1)/2)+f.a[i]*(n==2?i*(i-1)/2:n==1?i:1);
        return inflate(t,upper(f.e*10)); // binom(i,n) 2^{n-i} <=10, i>=5
    };
    Arb rho=m.a[1],eta=rho/(R-rho);
    Arb result=der(slope,2)+hull(Arb(".13"),Arb(".23"))*der(y.u,2)
        -Arb(".05")*(eta*abs(der(y.u,1))+eta*eta*abs(der(y.u,0)));
    cout<<"convex test "<<rho.str(5)<<" "<<result.str(6)<<" u="<<y.u.range().str(4)<<" positive="<<positive<<endl;
    return result>0 && y.u.a[0]>0;
}
long visit(Arb a,Arb b,int depth){
    if(sweep(a,b,false)){return 1;}
    require(depth<30,"mass coverage");
    auto c=mid((a+b)/2);
    return visit(a,c,depth+1)+visit(c,b,depth+1);
}
void run(int id){
    Precision prec(160);
    Arb mu(center),h(".0001");
    if(id==0)require(sweep(mu-2*h,mu+2*h,true),"basin");
    else if(id==1)point::run();
    else{
        Arb a=id==2?Arb(".001"):mu+h,b=id==2?mu-h:Arb(".44");
        auto n=visit(a,b,0);
        cout<<id<<" certified leaves "<<n<<endl;
    }
}
}
