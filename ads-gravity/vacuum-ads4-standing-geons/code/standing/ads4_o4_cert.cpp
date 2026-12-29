// Independent Fourier-series replay of the covariant equations.
#include <grproof/arb_core.hpp>
#include <flint/fmpq_mpoly.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <tuple>
using namespace grproof;
using namespace std;
struct Rat {
    fmpq_t v;
    Rat(long n=0,long d=1){fmpq_init(v);require(d>0,"denominator");fmpq_set_si(v,n,d);}
    explicit Rat(const string&s):Rat(){require(!fmpq_set_str(v,s.c_str(),10),"rational");fmpq_canonicalise(v);}
    Rat(const Rat&r):Rat(){fmpq_set(v,r.v);}
    Rat& operator=(Rat r){fmpq_swap(v,r.v);return *this;}
    ~Rat(){fmpq_clear(v);}
    bool zero()const{return fmpq_is_zero(v);}
    string str()const{return owned_string(fmpq_get_str(nullptr,10,v));}
    Arb ball()const{Arb a;arb_set_fmpq(a.v,v,precision);return a;}
    friend Rat operator+(const Rat&a,const Rat&b){Rat t;fmpq_add(t.v,a.v,b.v);return t;}
    friend Rat operator-(const Rat&a,const Rat&b){Rat t;fmpq_sub(t.v,a.v,b.v);return t;}
    friend Rat operator*(const Rat&a,const Rat&b){Rat t;fmpq_mul(t.v,a.v,b.v);return t;}
    friend Rat operator/(const Rat&a,const Rat&b){require(!b.zero(),"division");Rat t;fmpq_div(t.v,a.v,b.v);return t;}
};
static fmpq_mpoly_ctx_t ctx;
struct Scope { Scope(){fmpq_mpoly_ctx_init(ctx,4,ORD_LEX);} ~Scope(){fmpq_mpoly_ctx_clear(ctx);flint_cleanup_master();} } scope;
struct Poly {
    fmpq_mpoly_t v;
    Poly(){fmpq_mpoly_init(v,ctx);}
    Poly(long n):Poly(){fmpq_mpoly_set_si(v,n,ctx);}
    Poly(const Poly&p):Poly(){fmpq_mpoly_set(v,p.v,ctx);}
    Poly(Poly&&p)noexcept:Poly(){fmpq_mpoly_swap(v,p.v,ctx);}
    ~Poly(){fmpq_mpoly_clear(v,ctx);}
    Poly& operator=(Poly p){fmpq_mpoly_swap(v,p.v,ctx);return *this;}
    bool zero()const{return fmpq_mpoly_is_zero(v,ctx);}
    static Poly gen(int i){Poly p; fmpq_mpoly_gen(p.v,i,ctx);return p;}
    Poly diff(int i)const{Poly p;fmpq_mpoly_derivative(p.v,v,i,ctx);return p;}
    friend Poly operator+(const Poly&a,const Poly&b){Poly t;fmpq_mpoly_add(t.v,a.v,b.v,ctx);return t;}
    friend Poly operator-(const Poly&a,const Poly&b){Poly t;fmpq_mpoly_sub(t.v,a.v,b.v,ctx);return t;}
    friend Poly operator*(const Poly&a,const Poly&b){Poly t;fmpq_mpoly_mul(t.v,a.v,b.v,ctx);return t;}
    Poly power(int n)const{Poly p;require(n>=0 && fmpq_mpoly_pow_ui(p.v,v,n,ctx),"power");return p;}
};
static Poly C,U,Z,S,V;
struct F {
    Poly p;
    int a=0,b=0,d=0; // s^a c^b (1-u^2)^d
    F()=default;
    F(Poly x,int i=0,int j=0,int k=0):p(std::move(x)),a(i),b(j),d(k){}
    bool zero()const{return p.zero();}
    Poly lift(int i,int j,int k)const{
        require((a-i)%2==0,"radial parity");
        Poly t=p;
        if(a!=i)t=t*S.power((a-i)/2);
        if(b!=j)t=t*C.power(b-j);
        if(d!=k)t=t*V.power(d-k);
        return t;
    }
    void reduce(){
        if(zero())return;
        Poly q;
        auto cancel=[&](const Poly&f,int&n,int stride){
            while(fmpq_mpoly_divides(q.v,p.v,f.v,ctx)){p=std::move(q);n+=stride;}
        };
        cancel(C,b,1);cancel(S,a,2);cancel(V,d,1);
    }
    F operator-()const{return {0-p,a,b,d};}
    friend F operator+(const F&x,const F&y){
        if(x.zero())return y;
        if(y.zero())return x;
        int i=min(x.a,y.a),j=min(x.b,y.b),k=min(x.d,y.d);
        return {x.lift(i,j,k)+y.lift(i,j,k),i,j,k};
    }
    friend F operator-(const F&x,const F&y){return x+(-y);}
    friend F operator*(const F&x,const F&y){
        if(x.zero()||y.zero())return {};
        return {x.p*y.p,x.a+y.a,x.b+y.b,x.d+y.d};
    }
    F operator*(const Rat&r)const{
        F t=*this;fmpq_mpoly_scalar_mul_fmpq(t.p.v,p.v,r.v,ctx);return t;
    }
    F dx()const{return {C*(a*C*p-S*p.diff(0)+(1-C*Z)*p.diff(2))-b*S*p,a-1,b-1,d};}
    F du()const{return {V*p.diff(1)-2*d*U*p,a,b,d-1};}
};
using Mat=array<array<F,4>,4>;
using Conn=array<Mat,4>;
using Key=tuple<int,int,int>;
const int idx[]={0,1,2,3};
const Rat nu(-3663,2240),shear(21,16);
map<Key,Mat> metric;
map<Key,Conn> gamma_map;
array<F,4> ig;
Mat equation(Key t){
    auto [n,k,r]=t;
    auto& h=metric[t];
    auto& g=gamma_map[t];
    vector<pair<Key,Key>> parts;
    for(int u=0;u<=n;++u)for(int j=-u;j<=u;j+=2){
        if(abs(k-j)>n-u)continue;
        if(!r||u<n)parts.push_back({{u,j,0},{n-u,k-j,r}});
        if(r&&u>0)parts.push_back({{u,j,r},{n-u,k-j,0}});
    }
    auto derivative=[&](int i,auto get){
        const F& x=get(t);
        if(i==1)return x.dx();
        if(i==2)return x.du();
        if(i==3)return x*(r?2:0);
        F f=x*(3*k);
        if(n>=3 && abs(k)<=n-2){
            f=f+get(Key(n-2,k,r))*(nu*k);
            if(r==2)f=f+get(Key(n-2,k,1))*shear;
        }
        return f;
    };
    Conn dh;
    for(int i:idx)for(int j:idx)for(int l:idx)
        dh[i][j][l]=derivative(i,[&](Key u)->const F&{return metric.at(u)[j][l];});
    for(int a:idx)for(int i:idx)for(int j=i;j<4;++j){
        F x=(dh[i][a][j]+dh[j][a][i]-dh[a][i][j])*Rat(1,2);
        for(auto [u,v]:parts)if(get<0>(u)>0)for(int l:idx)
            x=x-metric.at(u)[a][l]*gamma_map.at(v)[l][i][j];
        x=x*ig[a];x.reduce();g[a][i][j]=g[a][j][i]=x;
    }
    Mat e;
    for(int i:idx)for(int j=i;j<4;++j){
        F x=h[i][j]*3;
        for(int a:idx){
            x=x+derivative(a,[&](Key u)->const F&{return gamma_map.at(u)[a][i][j];})
               -derivative(j,[&](Key u)->const F&{return gamma_map.at(u)[a][i][a];});
        }
        for(auto [u,v]:parts){
            const auto &p=gamma_map.at(u), &q=gamma_map.at(v);
            for(int a:idx)for(int l:idx)x=x+p[a][a][l]*q[l][i][j]-p[a][j][l]*q[l][i][a];
        }
        x.reduce();e[i][j]=e[j][i]=x;
        if(n<5)require(x.zero(),"Einstein residual");
    }
    return e;
}
struct Pair {
    Rat q,p;
    Arb ball()const{return q.ball()+p.ball()*pi()*pi();}
    Pair operator+(const Pair&x)const{return {q+x.q,p+x.p};}
    Pair operator-(const Pair&x)const{return {q-x.q,p-x.p};}
    Pair operator*(const Rat&r)const{return {q*r,p*r};}
    bool zero()const{return q.zero()&&p.zero();}
};
void show(const char*label,const Pair&x){
    cout<<label<<" = "<<x.q.str()<<" + ("<<x.p.str()<<") pi^2   "<<x.ball().canonical(25)<<"\n";
}
// Finite parts of individual terms. Logs are retained symbolically until the sum.
struct Moment {
    Pair value;
    array<Rat,2> log;
    Moment operator+(const Moment&x)const{
        return {value+x.value,{log[0]+x.log[0],log[1]+x.log[1]}};
    }
    Moment operator*(const Rat&x)const{return {value*x,{log[0]*x,log[1]*x}};}
};
Moment primitive(int n,int j){
    require(j>=0&&j<=3,"degree");
    Moment m{};
    if(j%2){
        if(n==-1){m.log.at(j/2)=1;return m;}
        (j==1?m.value.q:m.value.p)=Rat(1,1<<j);
        return (m+primitive(n+1,j-1)*(-j))*(Rat(1)/Rat(n+1));
    }
    if(!n){(j?m.value.p:m.value.q)=Rat(1,(1<<(j+1))*(j+1));return m;}
    int l=n>0?n-1:n+1;
    if(j)m=primitive(l,j-1)*j;
    if(n>0)return (primitive(n-2,j)*(n-1)+m)*Rat(1,n);
    return (primitive(n+2,j)*(n+2)+m*(-1))*(Rat(1)/Rat(n+1));
}
Pair integrate(F f){
    f.reduce();
    if(f.zero())return {};
    require(!(f.a%2)&&f.b>=0&&f.d>=0,"integrand pole");
    Poly p=f.lift(f.a,0,0);
    Moment sum{}; Rat logp;
    Arb enclosed;
    for(long i=0;i<fmpq_mpoly_length(p.v,ctx);++i){
        long e[4]; Rat b;
        fmpq_mpoly_get_term_exp_si(e,p.v,i,ctx);
        if(e[1]%2)continue;
        fmpq_mpoly_get_term_coeff_fmpq(b.v,p.v,i,ctx);
        require(e[0]%2==e[2]%2 && e[3]<=1,"parity");
        b=b*Rat(2,1+e[1]);
        for(int j=0;j<=e[0]/2;++j){
            Moment m=primitive(f.a-e[2]+2*j,e[2]);
            if(e[3]){
                require(m.value.p.zero()&&m.log[1].zero(),"pi degree");
                m.value={0,m.value.q};
                logp=logp+m.log[0]*b;m.log[0]=0;
            }
            enclosed=enclosed+m.value.ball()*b.ball();
            sum=sum+m*b;
            b=b*Rat(j-e[0]/2,j+1);
        }
    }
    require(logp.zero()&&sum.log[0].zero()&&sum.log[1].zero(),"log obstruction");
    require((enclosed-sum.value.ball()).contains_zero()&&enclosed.finite(),"ball mismatch");
    if(sum.value.zero())require(enclosed.contains_zero(),"projected zero");
    else require(enclosed.disjoint_from_zero(),"projection sign");
    return sum.value;
}
Pair project(const Mat&h,const Mat&e){
    F tr,src,x;
    for(int i:idx){
        tr=tr+h[i][i]*ig[i];src=src+e[i][i]*ig[i];
        for(int j:idx)x=x+h[i][j]*e[i][j]*ig[i]*ig[j];
    }
    return integrate((x-tr*src*Rat(1,2))*F(1,2,-4));
}
map<Key,Mat> tests;
void load_records(istream&in,bool test){
    int n,k,r,i,j,a,b,d,count;
    while(in>>n){
        require(bool(in>>k>>r>>i>>j>>a>>b>>d>>count)&&!(d%2)&&count>0,"header");
        F x(0,a,b,d/2);
        for(int l=0;l<count;++l){
            unsigned long e[4];string s;
            require(bool(in>>e[0]>>e[1]>>e[2]>>e[3]>>s),"coefficient");
            Rat q(s);
            require(q.ball().finite()&&q.ball().disjoint_from_zero(),"coefficient enclosure");
            fmpq_mpoly_set_coeff_fmpq_ui(x.p.v,q.v,e,ctx);
        }
        require(fmpq_mpoly_length(x.p.v,ctx)==count,"repeated exponent");
        auto& m=(test?tests:metric)[{n,k,r}];
        require(m.at(i).at(j).zero(),"duplicate");
        m[i][j]=m[j][i]=x;
        if(!test){
            if(((i==0)+(j==0)+(r==2))%2)x=-x;
            auto& y=metric[{n,-k,r}];
            if(!k)require((y[i][j]-x).zero(),"static parity");
            y[i][j]=y[j][i]=x;
        }
    }
    require(in.eof(),"data format");
}
void replay(){
    C=Poly::gen(0);U=Poly::gen(1);Z=Poly::gen(2);S=1-C*C;V=1-U*U;
    ig={F(1,0,2),F(1,0,2),F(1,-2,2,1),F(-1,-2,2,-1)};
    auto& h=metric[{0,0,0}];
    for(int i:idx)h[i][i]=F(i==3?-1:1,-ig[i].a,-ig[i].b,-ig[i].d);
    require(metric.size()==43&&tests.size()==31,"harmonic count");
    for(auto& [key,field]:metric)equation(key);
    cout<<"Ric+3g   43 Fourier records x 10 components zero\n";
    array<Pair,3> results;
    for(int r=0;r<3;++r){
        Mat test=metric.at({1,-1,r?1:0});
        for(int i:idx)for(int j:idx)if((i==3)!=(j==3))test[i][j]=-test[i][j];
        results[r]=project(test,equation({5,1,r}))*(r?Rat(1,54):Rat(4,9));
        int count=0;
        for(int k:{3,5}){
            auto e=equation({5,k,r});
            for(int l=2;l<3*k;l+=(r?1:2)){
                require(project(tests.at({k,l,r?1:0}),e).zero(),"higher resonance");++count;
            }
        }
        cout<<"column "<<r<<" higher projections zero "<<count<<"\n";
    }
    auto [w,x,y]=results;
    Pair c=w-x,b=y-w,disc=c*shear;
    require((c-Pair{Rat(1155785373,89689600),Rat(-65414871,37486592)}).zero(),"FF 28-29");
    require((w-Pair{Rat(-12553250924493L,40180940800L),Rat(101274460461L,2624061440L)}).zero(),"frequency");
    require((y-Pair{Rat(-969994324591L,3652812800L),Rat(149831431587L,5248122880L)}).zero(),"sine");
    cout<<"endpoints scaled by 10^-25\n";
    show("omega2",{nu,0});show("omega4",w);show("X",x);show("Y",y);
    show("b",{shear,0});show("b4",b);show("c4",c);show("b*c4",disc);
    require(disc.ball().is_strictly_negative(),"elliptic sign");
    cout<<"sqrt(-b*c4) "<<sqrt(-disc.ball()).canonical(25)<<"\ntrace = 0 through order four\n";
}
int main(int argc,char**argv){
    Precision prec(512);
    if(argc==1){
        string data;getline(cin,data,'|');istringstream input(data);
        load_records(input,false);load_records(cin,true);
    }else{
        require(argc==3,"metric + tests");ifstream a(argv[1]),b(argv[2]);
        load_records(a,false);load_records(b,true);
    }
    replay();
    metric.clear();gamma_map.clear();tests.clear();C=U=Z=S=V=Poly();
}
