// Direct FLINT API. No manuscript headers, step code, guide states or bins of observables.
#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
using namespace std;
static long bits;
static string label;
static int step;
static bool autonomous;
void test(bool b,const string& msg){if(!b)throw runtime_error(label+" "+to_string(step)+" "+msg);}
struct A {
    arb_t t;
    A(long n=0){arb_init(t);arb_set_si(t,n);}
    A(const A& x){arb_init(t);arb_set(t,x.t);}
    A& operator=(const A& x){arb_set(t,x.t);return *this;}
    ~A(){arb_clear(t);}
};
#define BIN(sym,fn) A operator sym(const A& x,const A& y){A z;fn(z.t,x.t,y.t,bits);return z;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
bool operator<(const A& x,const A& y){return arb_lt(x.t,y.t);}
bool operator>(const A& x,const A& y){return y<x;}
A pos(const A& x){A z;arb_abs(z.t,x.t);return z;}
A mid(const A& x){A z;arb_get_mid_arb(z.t,x.t);return z;}
A root(const A& x){A z;arb_sqrt(z.t,x.t,bits);return z;}
A ex(const A& x){A z;arb_exp(z.t,x.t,bits);return z;}
A err(long k){A z(1);arb_mul_2exp_si(z.t,z.t,-k);return z;}
A widen(A a,long k){arb_add_error_2exp_si(a.t,-k);return a;}
A span(const A& a,const A& b){A z;arb_union(z.t,a.t,b.t,bits);return z;}
A clip(const A& a,const A& b){A z;test(arb_intersection(z.t,a.t,b.t,bits),"empty");return z;}
A sq(const A& a){return a*a;}
long down(const A& a){arf_t f;arf_init(f);arb_get_lbound_arf(f,a.t,bits);
    long n=arf_get_si(f,ARF_RND_FLOOR);arf_clear(f);return n;}
void box(const A& a){cout<<" "<<down(a*10000000000L)<<" "<<-down(a*(-10000000000L));}
using V=array<A,3>;
A tr(const V& a){return a[0]+a[2]+a[1];}
A norm(const V& a){return sq(a[0])+sq(a[2])+sq(a[1]);}
V ric(const V& m){V r;for(int i=0;i<3;i++)r[i]=(sq(m[i])-sq(m[(i+2)%3]-m[(i+1)%3]))/2;return r;}
struct State {V q,m;};
State scale(State u,const A& Q){
    test(Q>0,"clock");for(int i=0;i<3;i++){u.m[i]=u.m[i]/Q;u.q[i]=u.q[i]/Q;}return u;}
State physical(State u){return scale(u,tr(u.q));}
int residualBits;
void endpoint(const State& u){
    for(auto& n:u.m)test(n>0,"sign");
    A H=1+tr(ric(u.m))-norm(u.q);
    test(arb_contains_zero(H.t)&&pos(H)<err(102),"Hamiltonian");
    while(!(pos(H)<err(residualBits)))residualBits--;
}
// Coefficients of q, m and pairwise differences m_j-m_k.
struct Series {
    static const int cap=185;
    arb_ptr v=_arb_vec_init(cap);
    ~Series(){_arb_vec_clear(v,cap);}
    void set(int j,const A& a){arb_set(v+j,a.t);}
    A get(int j)const{A a;arb_set(a.t,v+j);return a;}
    A product(const Series& b,int j)const{
        A a;arb_dot(a.t,nullptr,0,v,1,b.v+j,-1,j+1,bits);return a;}
    A size(const A& R,int k)const{
        A a;for(int j=k;j>=0;j--)a=R*a+pos(get(j));return a;}
};
struct Segment {
    State u;
    int k=124;
    A h;
    bool drift;
    Series q[3],m[3],diff[3];
    Segment(const State& a):u(a){
        A s=tr(u.m);
        drift=s<err(232);
        if(drift){h=12;for(auto& x:u.q)test(pos(widen(x,300))<2,"drift");return;}
        h=A(7)/128;
        for(int limit:{2,5,10,20,35,75})if(s<err(limit))h=2*h;
        if(h>2)k=176;
        for(int i=0;i<3;i++){q[i].set(0,u.q[i]);m[i].set(0,u.m[i]);}
        for(int j=0;j<k;j++)for(int i=0;i<3;i++){
            diff[i].set(j,m[(i+1)%3].get(j)-m[(i+2)%3].get(j));
            A rhs=m[i].product(m[i],j)-diff[i].product(diff[i],j);
            q[i].set(j+1,rhs/(2*j+2));
            m[i].set(j+1,(-2)*m[i].product(q[i],j)/(j+1));
        }
        A R=4*h;test(10*R<k+1,"disk minimum");
        for(int i=0;i<3;i++)for(auto* p:{q+i,m+i})
            test(5*R*sq(1+p->size(R,k))<2*(k+1),"disk");
    }
    State at(const A& t,A& elapsed)const{
        State v;elapsed=0;
        for(int i=0;i<3;i++){
            A x,avg;
            if(drift){x=avg=widen(u.q[i],300);}
            else {
                for(int j=k;j>=0;j--){
                    A c=q[i].get(j);x=t*x+c;avg=t*avg+c/(j+1);
                }
                x=widen(x,2*k+2);avg=widen(avg,2*k+2);
            }
            A integral=t*avg;elapsed=elapsed+integral;
            v.q[i]=x;v.m[i]=u.m[i]*ex((-2)*integral);
        }
        return v;
    }
    // Root is known by signs. Every intersection retains all true roots.
    State solve(int axis,const A& target,const State& tube,A& dt)const{
        A d=axis<0?tr(tube.q):ric(tube.m)[axis];test(d>0,"Newton derivative");
        A s=span(0,h);
        for(int j=0;j<10;j++){
            A t=mid(s);
            test(arb_is_nonnegative(t.t)&&arb_le(t.t,h.t),"midpoint");
            State v=at(t,dt);
            s=clip(s,t+(target-(axis<0?dt:v.q[axis]))/d);
        }
        return physical(at(s,dt));
    }
};
struct C {A a,b;};
C operator+(const C& u,const C& v){return {u.a+v.a,u.b+v.b};}
C operator*(const C& u,const C& v){return {u.a*v.a-u.b*v.b,u.b*v.a+u.a*v.b};}
// Compute magnetic part from the cyclic Koszul coefficients.
array<C,3> field(const State& z){
    V r=ric(z.m);auto p=z.q,n=z.m;array<C,3> w;
    for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        A B=((n[i]+n[k]-n[j])*(p[i]-p[k])+(n[i]+n[j]-n[k])*(p[i]-p[j]))/2;
        w[i]={r[i]+p[i]*(p[j]+p[k]),B};
    }
    return w;
}
A weyl(const State& z){
    auto w=field(z);C I{},J=C{3,0};
    for(auto& t:w){I=I+t*t;J=J*t;}
    // For traceless 3x3 matrices tr(W^3)=3 det W. Allow trace errors 2^-59.
    for(C* t:{&I,&J}){t->a=widen(t->a,59);t->b=widen(t->b,59);}
    test(I.a>A(13)/100,"I");
    C num=J*J,den=I*I*I;
    A d=sq(den.a)+sq(den.b);test(d>0,"I denominator");
    return (-8)*(num.a*den.a+num.b*den.b)/(9*d);
}
void bounds(const State& z){
    test(pos(z.m[0])+pos(z.m[1])+pos(z.m[2])<A(132)/100,"n");
    test(norm(z.q)<A(112)/100,"M");
    A cur;for(auto& w:field(z))cur=cur+sq(w.a)+sq(w.b);
    test(cur<A(5)/2,"EB");
}
int negative(const V& p){for(int i=0;i<3;i++)if(p[i]<0)return i;throw runtime_error("negative");}
A readRatio(const V& p){
    int i=negative(p);A a=p[(i+1)%3],b=p[(i+2)%3];
    test(a>A(3)/10&&b>A(3)/10&&pos(a-b)>A(12)/100,"spectrum");return a>b?a/b:b/a;}
V kas(const A& u){A d=1+u*(u+1);return {(-1)*u/d,(1+u)/d,u*(u+1)/d};}
V next(V p){int i=negative(p);A b=p[i];for(int j=0;j<3;j++){
    p[j]=(j==i?(-1)*b:p[j]+2*b)/(1+2*b);}
    return p;}
struct Record {string w;V r,k;};
struct Event {long witness,exit;};
Record orbit(string w,const vector<Event>& ev){
    label=w;step=0;residualBits=bits;A u=A(3)/2;
    for(int j=2;j>=0;j--)u=(w[j]-'0')+1/u;
    V g=kas(u);State a;A nu=err(7),tau;
    for(int i=0;i<3;i++){
        a.q[i]=(1+root(1+9*sq(nu)/4)*(3*g[i]-1))/3;a.m[i]=nu;}
    endpoint(physical(a));
    Record rec{w,{},{}};int era=0,mask=0,cross=0,leg=0;
    auto read=[&](const State& z,bool start){
        for(int i=0;i<3;i++)test(pos(g[i]-z.q[i])<A(7)/1000&&pos(z.q[i])>A(1)/5,"plateau");
        A r=readRatio(z.q);test(pos(r-readRatio(g))<A(start?14:30)/1000,"Kasner ratio");
        cout<<"sample "<<leg;box(r);for(auto& x:z.q)box(x);
        if(start){
            test(era<3,"index");A K=weyl(z);
            test(w[era]=='1'?(r<A(174)/100&&K<A(-118)/1000):(r>A(237)/100&&K>A(-92)/1000),"digit");
            rec.r[era]=r;rec.k[era++]=K;box(K);
        }
        cout<<"\n";
    };
    cout<<"word "<<w<<"\n";read(physical(a),true);
    bool witnessed=false,seen=false;
    while(!(tau>1088)){
        test(++step<15000,"steps");
        a=scale(a,mid(tr(a.q)));
        Segment s(a);A dt,dummy;
        State tube=s.at(span(0,s.h),dummy),z=physical(tube),end=s.at(s.h,dt);
        bounds(z);endpoint(physical(end));test(dt>0,"time");
        if(leg<int(ev.size())){
            int b=negative(g);
            for(int j=0;j<3;j++)if(j!=b)test(pos(z.m[j])<A(2)/100,"passive");
            if(!(pos(z.q[b])>A(1)/100)){
                auto r=ric(z.m);
                test(z.m[b]>A(51)/100&&tr(r)<A(-11)/100&&r[b]-z.q[b]*tr(r)>A(11)/100,"slope");
            }
            if(!seen&&end.q[b]>0){
                test(a.q[b]<0,"bracket");A time;auto at=s.solve(b,0,tube,time);
                test(at.m[b]>A(51)/100&&arb_contains_zero(at.q[b].t),"zero");
                cout<<"root "<<b;box(tau+time);box(at.m[b]);cout<<"\n";
                seen=true;mask|=1<<b;cross++;
            }
            auto clock=[](long n){return span(A(n)/100000000,A(n+1)/100000000);};
            A post=clock(ev[leg].witness),exit=clock(ev[leg].exit);
            if(!witnessed&&(autonomous?seen:tau+dt>post)){
                test((autonomous||tau<post)&&seen,"post ordering");
                State q=autonomous?physical(end):s.solve(-1,post-tau,tube,dummy);
                test(q.q[b]>0&&q.m[b]>A(52)/100,"witness");
                cout<<"post "<<b;box(q.m[b]);cout<<"\n";witnessed=true;
            }
            if(autonomous?(seen&&tr(physical(end).m)<A(4)/1000):tau+dt>exit){
                if(autonomous){exit=tau+dt;cout<<"autoexit "<<b;box(exit);cout<<"\n";}
                test(tau<exit&&witnessed&&exit<1088,"exit ordering");
                State q=autonomous?physical(end):s.solve(-1,exit-tau,tube,dummy);
                test(q.q[b]>0&&tr(q.m)<A(4001)/1000000,"exit");
                g=next(g);leg++;
                read(q,leg==w[0]-48||leg==w[0]+w[1]-96);
                if(leg<int(ev.size())){
                    int j=negative(g);test(z.q[j]<0,"exit overlap");
                    for(int i=0;i<3;i++)if(i!=j)test(pos(z.m[i])<A(2)/100,"new passive");
                }
                witnessed=seen=false;
            }
        }
        a=end;tau=tau+dt;
    }
    test(leg==int(ev.size())&&mask==7&&era==3&&cross==leg,"coverage");
    cout<<"end "<<w<<" "<<step<<" "<<residualBits;box(tau);cout<<endl;return rec;
}
void passive(){
    int count=0;
    for(int n=1;n<=8;n++)for(int code=0;code<(1<<n);code++){
        A u=A(3)/2;
        for(int j=n-1;j>=0;j--)u=1+((code>>j)&1?u:1/u);
        V p=kas(u);
        for(int j=0;j<n;j++){
            int b=negative(p),i=(b+1)%3,k=(b+2)%3;
            if(p[i]>p[k])swap(i,k);
            auto P=next(p);A a=2*P[b];
            test(((code>>j)&1)?P[b]<P[k]:P[b]>P[k],"branch");
            for(int sign:{1,-1}){
                A c=A(sign*(j+5))/11,F=A(n+1)/31,G=A(3-sign)/17;
                A A0=A(j+2)/7,C=A(n+j+1)/19;
                A D=(p[i]-p[b])*(A0+F)/(p[k]-p[i])-G;
                auto M=[&](A x,A h){
                    return (P[b]-P[i])*(A0+F+(P[b]+1)*h+c*x)
                         +(P[k]-P[i])*(D+G+(P[k]-1)*h-c*x);};
                A slope=(P[b]-P[k])*c;
                test(pos(slope)>0,"tie");
                A v=(-1)*a*(C+2*A0)/slope,H=C-2*F,r=M(v,H);
                test(arb_contains_zero(r.t)&&pos(r)<err(150),"solve");
                test(pos(M((-1)*v,H))>0&&pos(M(v,C))>0&&pos(M(v/2,H))>0,"passive mutants");
                swap(i,k);count++;
            }
            p=P;
        }
    }
    test(count==7172,"count");cout<<"passive "<<count<<"\n";
}
int main(int argc,char** argv){
    autonomous=argc==2&&string(argv[1])=="--auto";
    try{
        flint_set_num_threads(1);
        vector<vector<Event>> times(8);string w;
        for(int i=0;i<8;i++){
            if(!autonomous){cin>>w;}
            string expected="111";int n=3;
            for(int j=0;j<3;j++){int bit=(i>>(2-j))&1;expected[j]+=bit;n+=bit;}
            times[i].resize(n);if(autonomous)continue;
            test(w==expected,"input");
            for(auto& e:times[i])test(bool(cin>>e.witness>>e.exit),"input times");
        }
        cout<<"FLINT "<<flint_version<<endl;
        for(long level:{256,512}){
            bits=level;cout<<"bits "<<bits<<endl;passive();
            vector<Record> all;
            for(int i=0;i<8;i++){
                string name="111";for(int j=0;j<3;j++)name[j]+=(i>>(2-j))&1;
                all.push_back(orbit(name,times[i]));
            }
            for(int i=0;i<8;i++)for(int j=0;j<i;j++){
                A mx;int first=-1;
                for(int l=0;l<3;l++){
                    if(first<0&&all[i].w[l]!=all[j].w[l])first=l;
                    A d=pos(all[i].r[l]-all[j].r[l]);
                    if(!l)test(d>A(364)/10000,"initial separation");
                    if(d>mx)mx=d;
                }
                test(first>=0&&mx>A(autonomous?9960:9965)/10000,"separation");
                A gap=pos(all[i].k[first]-all[j].k[first]);
                test(gap>A(26)/1000,"K separation");
                cout<<"pair "<<all[j].w<<" "<<all[i].w;box(mx);box(gap);cout<<"\n";
            }
        }
        cout<<"verified"<<endl;
    } catch(const exception& e){cerr<<e.what()<<endl;return 1;}
    flint_cleanup_master();
}
