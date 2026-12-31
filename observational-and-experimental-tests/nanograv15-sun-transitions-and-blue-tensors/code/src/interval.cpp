// Independent FLINT/Arb implementation, one std::thread, no assertions.
// All decisions use separated balls. Data are binary64 values or decimal strings.
#include <flint/arb.h>
#include <flint/flint.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <vector>
#include <limits>
using namespace std;
constexpr slong bits=224;
void need(bool x,const string& name){if(!x) throw runtime_error(name);}
struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    Ball(int n):Ball(){arb_set_si(v,n);}
    explicit Ball(const char *s):Ball(){need(!arb_set_str(v,s,bits),"parse");}
    Ball(const Ball& x):Ball(){arb_set(v,x.v);}
    Ball& operator=(const Ball& x){arb_set(v,x.v);return *this;}
    ~Ball(){arb_clear(v);}
};
using B=Ball;
B operator""_b(const char* x,size_t){return B(x);}
#define OP(sym,fun) B operator sym(const B&a,const B&b){B z;fun(z.v,a.v,b.v,bits);return z;}
OP(+,arb_add)
OP(-,arb_sub)
OP(*,arb_mul)
OP(/,arb_div)
#undef OP
bool operator<(const B&a,const B&b){return arb_lt(a.v,b.v);}
bool operator>(const B&a,const B&b){return b<a;}
B ln(const B&a){B z;arb_log(z.v,a.v,bits);return z;}
B expb(const B&a){B z;arb_exp(z.v,a.v,bits);return z;}
B power(const B&a,const B&b){B z;arb_pow(z.v,a.v,b.v,bits);return z;}
B hull(const B&a,const B&b){B z;arb_union(z.v,a.v,b.v,bits);return z;}
B rel(const B&d){if(arb_is_zero(d.v))return 1;need(!arb_contains_zero(d.v),"exprel");B z;arb_expm1(z.v,d.v,bits);return z/d;}
ostream& operator<<(ostream& o,const B&a){
    need(arb_is_finite(a.v),"finite");char *p=arb_get_str(a.v,18,0);o<<p;flint_free(p);return o;
}
using Vec=vector<B>;
using Row=array<B,3>;
using Table=vector<Row>;
Table read_table(const string& file,int n,int first,int second,int third){
    ifstream in("data/raw/"+file);string line;Table t;
    while(getline(in,line)){
        if(line.empty()||line[0]=='#')continue;
        istringstream stream(line);vector<string> cells;string s;
        while(stream>>s)cells.push_back(s);
        need(int(cells.size())==n,"table width");
        Row next{B(cells.at(first).c_str()),B(cells.at(second).c_str()),B(cells.at(third).c_str())};
        need(t.empty()||t.back()[0]<next[0],"table sort");
        need(next[1]>0&&next[2]>0,"table positivity");
        t.push_back(next);
    }
    need(!t.empty(),"missing table");
    return t;
}
Vec binary(ifstream& in,int n){
    Vec a(n);static_assert(sizeof(double)==8 && numeric_limits<double>::is_iec559);
    for(B& x:a){double v;need(bool(in.read(reinterpret_cast<char*>(&v),8)),"binary");arb_set_d(x.v,v);need(arb_is_finite(x.v),"input");}
    return a;
}
B linear(const Row&a,const Row&b,const B&x,int j){
    need(a[0]<x&&x<b[0],"cell");
    return ((x-a[0])*b[j]+(b[0]-x)*a[j])/(b[0]-a[0]);
}
B D(const Table&tab,const B&x){
    if(x<tab.front()[0])return tab.front()[1];
    for(size_t j=1;j<tab.size();++j)if(x<tab[j][0]){
        const Row &a=tab[j-1],&b=tab[j];need(a[0]<x,"transfer knot");
        return expb(ln(a[1])+ln(b[1]/a[1])*ln(x/a[0])/ln(b[0]/a[0]));
    }
    throw runtime_error("transfer domain");
}
// Exact interpolant area using the actual stored grid, including partial cells.
struct Distribution{
    const Vec &x,&v;
    Vec acc;
    Distribution(const Vec&grid,const Vec&density):x(grid),v(density),acc(grid.size()){
        for(size_t j=1;j<x.size();++j)
            acc[j]=acc[j-1]+(x[j]-x[j-1])*expb(v[j-1])*rel(v[j]-v[j-1]);
        need(acc.back()>".998"_b && acc.back()<"1.002"_b,"norm");
    }
    B at(const B&y,const B&conv)const{
        B z=ln(y/conv)/(2*ln(10));
        for(size_t j=1;j<x.size();++j)if(z<x[j]){
            need(x[j-1]<z,"marginal cell");
            B dx=z-x[j-1],d=dx*(v[j]-v[j-1])/(x[j]-x[j-1]);
            return (acc[j-1]+dx*expb(v[j-1])*rel(d))/acc.back();
        }
        throw runtime_error("support");
    }
};
void verify(){
    cout<<"Arb bits "<<bits<<" one worker\n";
    B pi;arb_const_pi(pi.v,bits);
    B H=100000/"3.0856775814913673e22"_b;
    B pivot=299792458/(40*pi*"3.0856775814913673e22"_b);
    ifstream in("hd.bin",ios::binary);
    Vec f=binary(in,30),x=binary(in,10000),conv;
    for(int i=0;i<30;++i){
        need(f[i]>0 && (!i||f[i-1]<f[i]),"frequency");
        conv.push_back(8*power(pi,4)*power(f[i],5)/(H*H*f[0]));
    }
    for(int i=0;i<10000;++i){
        B diff=x[i]+9-B(5)*i/9999;
        need(diff<"1e-14"_b&&diff>"-1e-14"_b&&(!i||x[i-1]<x[i]),"KDE grid");
    }
    Table g=read_table("standardmodel2018.dat",5,0,1,3);
    Table tr=read_table("transferfunction.dat",5,1,2,2);
    need(g.size()==10000&&tr.size()==10000,"lengths");
    B hsq=power(".679"_b,2),limit=hsq*"2.8e-9"_b;
    for(string tag:{"O3","O4a"}){
        auto tab=read_table("UL_array_"+tag+"_final.txt",2,0,1,1);
        int flats=0;
        for(auto&row:tab)if(arb_is_zero(row[0].v)){
            ++flats;cout<<tag<<" flat Y "<<row[1]*hsq<<'\n';
            if(tag=="O4a")need(row[1]*hsq<limit,"O4a");
        }
        need(flats==1,"flat row");
    }
    Vec k;for(int j=0;j<14;++j)k.push_back(D(tr,f[j]));
    need(tr.front()[0]>0 && tr.back()[0]>25 && k[1]<"1.1e-6"_b,"transfer");
    for(size_t j=0;j<tr.size();++j){
        auto& p=tr[j];
        need(p[1]>k[1]/2 && p[1]>"6.7e-7"_b && p[1]<"1.307e-6"_b,"D range");
        if(j){auto& a=tr[j-1];need(ln(p[1]/a[1])+"0.85"_b*ln(p[0]/a[0])>0,"MD monotonicity");}
    }
    B yratio=k[7]/k[0]*power(f[7]/f[0],"1.15"_b),yc=k[7]/expb("5.75"_b);
    need(yratio<"7.5"_b && yc<"3e-9"_b && f[7]/f[0]>1,"MD pair");
    B low=power(f[1]/pivot,"0.75"_b),grow=power(B(25)/f[1],"0.75"_b);
    need(25/expb(5)>f[1] && low>1 && low<604720 && grow>22400000 && grow/expb(10)>900,"growth");
    need(limit<"1.3e-9"_b && "1e-10"_b*900/2>limit && ".036"_b*620000*"2.1e-9"_b*"1.1e-6"_b<"1e-10"_b,"blueNoGo");
    B revised=hsq*"3.9e-9"_b;
    need(revised<"1.7981e-9"_b && "1e-10"_b*900/2>revised && grow/expb(10)>1018,"revised flat screen");
    cout<<"revised flat Y "<<revised<<" lower bound 450/10000000000"<<char(10);
    cout<<"pivot "<<pivot<<" D2 "<<k[1]<<" low "<<low<<" growth "<<grow<<" attenuated "<<grow/expb(10)<<" ratio "<<yratio<<" edge8 "<<yc<<'\n';
    need(g.front()[0]<".005"_b && g.back()[0]>1000000000,"T support");
    int cells=0;
    for(size_t j=1;j<g.size();++j){
        auto &p=g[j-1],&q=g[j];
        if(q[0]<".005"_b || p[0]>10)continue;
        B gr=hull(p[1],q[1]),gs=hull(p[2],q[2]);
        need(gr>10 && gs<100 && gr/100*power(100/gs,B(4)/3)<"2.2"_b,"redshift");
        ++cells;
    }
    cout<<"thermal cells "<<cells<<'\n';
    for(int n:{3,4,5,6,7,8,9,10,30}){
        B l=".360"_b*n*n-"1.88"_b,s=".0182"_b*n*n-".194"_b;
        switch(n){
        case 3:l="1.175"_b;s=".0200"_b;break;
        case 4:l=".2392"_b*16;s=".00623"_b*16;break;
        case 5:l=".2875"_b*25;s=".01033"_b*25;break;
        case 8:l=".3356"_b*64;s=".01554"_b*64;break;
        case 10:l=".3347"_b*100;s=".01619"_b*100;break;
        }
        B rhs=pi*power(s,3)/(30*l*l),lo=0,hi=B(1)/8;
        auto excess=[&](B u){return u*u*(1-u)-rhs;};
        need(excess(lo)<0&&excess(hi)>0,"root bracket");
        for(int i=0;i<140;++i){
            B u=(lo+hi)/2,z=excess(u);
            if(z<0)lo=u;else{need(z>0,"root sign");hi=u;}
        }
        B u=hull(lo,hi),b=320/u-480,t=1-u,a=15*l/(4*pi*pi*(n*n-1)*power(t,4));
        need(t>".932"_b && t<1 && b>4000 && a<".19"_b && a>0 && a/2<".1"_b && "2.2"_b*(2+a)<6,"thermal bounds");
        cout<<"rank "<<n<<" t "<<t<<" beta "<<b<<" aD "<<a<<'\n';
    }
    B shift=".005"_b*40*power(".1"_b,".5"_b);
    B smin="1.9e-5"_b*shift,emin="1.65e-5"_b*shift*62/270;
    B as="2.65e-6"_b*6/100/4000,ae="1.3e-6"_b*6/100/16000000;
    need("1.67e-5"_b*11/142<"1.3e-6"_b && as+ae<"4e-11"_b,"peak");
    for(int i=0;i<30;++i){
        B r=(as*power(f[i]/smin,3)*power(B(7)/4,"3.5"_b)+ae*"3.8"_b*power(f[i]/emin,"2.8"_b))/(conv[i]*"1e-18"_b);
        need(r<".001132"_b,"thin floor");
        cout<<"floor ratio "<<i+1<<" "<<r<<'\n';
    }
    Vec pred[3];
    for(int id=0;id<3;++id){
        const B r[]={ "1.35e-12"_b,".0011"_b,"3.30e-12"_b };
        const B T[]={ "1.20"_b,".70"_b,".65"_b };
        const B n[]={ "2.25"_b,"1.10"_b,"2.20"_b };
        size_t j=1;while(g.at(j)[0]<T[id])++j;
        B gr=linear(g[j-1],g[j],T[id],1),gs=linear(g[j-1],g[j],T[id],2);
        B R=power(gr/90,".5"_b)*T[id]*"2.34865e-13"_b*power("3.931"_b/gs,B(1)/3)/(2*"2.435e18"_b*"6.582119569e-25"_b);
        B E=id?R*expb(5):R;
        need(r[id]>0&&r[id]<".036"_b&&R>f[1]&&E<25,"witness domain");
        auto P=[&](B z){return r[id]*"2.1e-9"_b*power(z/pivot,n[id]);};
        B a="1e-12"_b,u=P(a)*tr.front()[1],sum=0;
        need(a<tr.front()[0],"IR");
        auto through=[&](const B&b,const B&v){
            need(a<b,"integration order");
            sum=sum+ln(b/a)*u*rel(ln(v/u));a=b;u=v;
        };
        for(auto& row:tr){if(row[0]<R)through(row[0],P(row[0])*row[1]);else break;}
        B d=D(tr,R);
        through(R,P(R)*d);
        if(id)through(E,P(E)*d/expb(10));
        B budget=sum/"5.6e-6"_b;
        need(budget>0 && budget<".226"_b && (id==2?P(E)>1:P(E)<1),"witness cuts");
        cout<<"case "<<id<<" R "<<R<<" edge "<<E<<" DeltaN "<<budget<<" PT "<<P(E)<<'\n';
        for(int i=0;i<14;++i){
            need(f[i]<E && (f[i]<R || R<f[i]),"support");
            pred[id].push_back(P(f[i])*(f[i]<R?k[i]:d*power(R/f[i],2)));
        }
        need(pred[id][1]>"1e-10"_b,"target");
    }
    for(int i=0;i<30;++i){
        Vec density=binary(in,10000);
        Distribution dist(x,density);
        if(i>=14)continue;
        auto F=[&](const B&y){return dist.at(y,conv[i]);};
        if(i==0){B v=F("4.6e-10"_b);cout<<"CDF1 "<<v<<'\n';need(v>".975"_b,"bin 1");}
        if(i==1){B v=F("1e-10"_b);cout<<"CDF2 "<<v<<'\n';need(v<".000188"_b,"bin 2");}
        if(i==7){B v=F("3.5e-9"_b);cout<<"CDF8 "<<v<<'\n';need(v<".025"_b,"bin 8");}
        cout<<"bin "<<i+1;
        for(int id=0;id<3;++id){
            B v=F(pred[id][i]);
            need(id==1&&i==7?v<".025"_b:(v>".025"_b&&v<".975"_b),"marginal");
            cout<<" y "<<pred[id][i]<<" cdf "<<v;
        }
        cout<<'\n';
    }
    need(in.peek()==EOF,"trailing input");
    cout<<"PASS interval checks\n";
}
int main(){
    int rc=0;
    thread worker([&]{
        try{verify();}catch(const exception& e){cerr<<"REJECT "<<e.what()<<'\n';rc=1;}
        flint_cleanup();
    });
    worker.join();
    flint_cleanup_master();
    return rc;
}
