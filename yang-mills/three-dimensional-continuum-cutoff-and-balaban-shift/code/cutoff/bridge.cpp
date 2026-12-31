// Ball arithmetic for Wilson loop capacities, transfer budgets and radial cutoff.
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <map>
using namespace std;
static slong prec;
struct B {
    arb_t v;
    B(slong n=0){arb_init(v);arb_set_si(v,n);}
    B(const B& x){arb_init(v);arb_set(v,x.v);}
    B& operator=(const B& x){arb_set(v,x.v);return *this;}
    ~B(){arb_clear(v);}
};
B operator+(const B& a,const B& b){B t;arb_add(t.v,a.v,b.v,prec);return t;}
B operator-(const B& a,const B& b){B t;arb_sub(t.v,a.v,b.v,prec);return t;}
B operator*(const B& a,const B& b){B t;arb_mul(t.v,a.v,b.v,prec);return t;}
B operator/(const B& a,const B& b){B t;arb_div(t.v,a.v,b.v,prec);return t;}
bool operator<(const B& a,const B& b){return arb_lt(a.v,b.v);}
B sq(const B& x){return x*x;}
B root(const B& x){B t;arb_sqrt(t.v,x.v,prec);return t;}
B exponential(const B& x){B t;arb_exp(t.v,x.v,prec);return t;}
B logarithm(const B& x){B t;arb_log(t.v,x.v,prec);return t;}
B sine(const B& x){B t;arb_sin(t.v,x.v,prec);return t;}
void check(bool p,const char *s){if(!p)throw runtime_error(s);}
constexpr slong S=1000000000000L;
slong down(const B& x){
    B t=x*S,u;arb_floor(u.v,t.v,prec);
    fmpz_t z;fmpz_init(z);
    check(arb_get_unique_fmpz(z,u.v)&&fmpz_fits_si(z),"floor");
    slong a=fmpz_get_si(z);fmpz_clear(z);
    check(B(a)<t&&t<B(a+1),"strict enclosure");return a;
}
using Vec=vector<B>;
Vec conv(const Vec& x,const Vec& y){
    int n=int(x.size());Vec z(n);
    for(int i=0;i<n;++i)for(int j=0;j<n-i;++j)
        arb_addmul(z[i+j].v,x[i].v,y[j].v,prec);
    return z;
}
pair<B,B> capacity(int q,int n){
    Vec a(n),b(n),c(n);
    B central=1,f=1;
    for(int j=0;j<n;++j){
        if(j){central=central*(2*j-1)/(2*j);f=f/(3*j);}
        B term=central,sum=term*q;
        for(int r=1;r<=q;++r){
            term=r>j?B(0):term*(j-r+1)/(j+r);
            sum=sum+2*(q-r)*term;
        }
        a[j]=sum*f;b[j]=2*(central-term)*f;c[j]=central*f;
    }
    Vec v=conv(conv(a,b),c);
    B part=0;
    for(int j=n-1;j>=0;--j)part=part*(j+1)+v[j];
    part=part/6;
    B h,zero=0,x=B(n)/6;
    arb_hypgeom_bessel_i_scaled(h.v,zero.v,x.v,prec);
    B rem=B(2)/3*sq(sq(B(q)))*h*h*h;
    check(0<rem && 0<part,"capacity positive");
    if(q==1)check(part<B(2)/3 && B(2)/3<part+rem,"plaquette");
    else check(B(4*q*q)/(4*q+2)<part && B(2*q)/3<part,"resolvent");
    cout<<"capacity "<<q<<" "<<down(part)<<" "<<down(part+rem)+1<<" "<<down(rem)+1<<"\n";
    return {part,part+rem};
}
void radial(bool mutate){
    B pi;arb_const_pi(pi.v,prec);
    for(int n:{2,3}){
        B m=B(n)/(2*pi);
        for(int j:{4,8,16,64,256,0}){
            // g^2 L=24, j lattice sites, first cosine. j=0 denotes its limit.
            B k=j?2*j*sine(pi/j)/24:pi/12;
            B energy=288*sq(k),alpha=n*energy/(4*pi),kappa=1/energy;
            B w2=sq(alpha)+sq(k/(2*kappa)),u2=w2-alpha*n/6;
            B lo=(mutate?2:4)*kappa*root(u2),hi=4*kappa*root(w2);
            B constant=kappa*(B(n*(n*n-1))/12-(n*n-1)*alpha);
            B e0lo=constant+(n*n-1)*kappa*root(u2);
            B e0hi=constant+(n*n-1)*kappa*root(w2);
            check(0<u2 && lo<hi && 0<e0lo && e0lo<e0hi,"radial order");
            check(arb_overlaps((2*root(sq(m)*(1-B(n)/(6*alpha))+sq(k))).v,lo.v),"normalization");
            cout<<"radial "<<n<<" "<<j<<" "<<down(lo)<<" "<<down(hi)+1<<" "<<down(e0lo)<<" "<<down(e0hi)+1<<"\n";
        }
        cout<<"infrared "<<n<<" "<<down(2*m*root(1-1/(3*pi)))<<" "<<down(2*m)+1<<"\n";
    }
}
void transfer(bool mutate){
    for(auto [b,m]:map<int,slong>{{43000,148170335774L},{43535,35253100938L}}){
        B beta=B(b)/10000,M=B(m)/S,r=exponential(0-M);
        B x=r+B(1)/200,y=B(3)/4,z=B(1)/20;
        B l=(x+y+root(sq(x-y)+4*sq(z)))/2;
        check(r<l && l<1 && sq(z)<(1-x)*(1-y),"Schur budget");
        cout<<"budget "<<b<<" "<<down(r)+1<<" "<<down(l)+1<<" "<<down(0-logarithm(l))<<" "<<down(beta*M/12)<<" "<<down(beta*(0-logarithm(l))/12)<<"\n";
        for(int t:{10,20,50}){
            int k=0,q=1;
            while(beta*q<t){++k;q*=2;}
            if(mutate && t==10)q/=2;
            check(beta*q/2<t && t<beta*q,"nominal minimum");
            slong slack=(b*q-10000*t)*(S/10000)/(2*(q-1));
            cout<<"schedule "<<b<<" "<<t<<" "<<k<<" "<<q<<" "<<slack<<" "<<down(t*M/(6*q))<<" "<<down(t*(0-logarithm(l))/(6*q))<<"\n";
        }
    }
}
int main(int argc,char** argv){
    try{
        check(argc==2 || argc==3,"usage: bridge bits [mutation]");
        prec=stoi(argv[1]);check(prec==256||prec==512,"precision");
        flint_set_num_threads(1);
        string variant=argc==3?argv[2]:"";
        check(variant.empty() || variant=="step" || variant=="halve" || variant=="singlet","variant");
        transfer(variant=="step");radial(variant=="singlet");
        map<int,pair<B,B>> caps;
        for(int q:{1,2,4,8,16,32}){
            caps[q]=capacity(q,1024);
            if(q==2 && variant=="halve")check(caps[q].first<B(4)/3,"false halving");
        }
        for(int q:{2,4,8,16}){
            check(caps[2*q].second*B(2)/3<caps[q].first*caps[2].first,"two scales");
            cout<<"separation "<<q<<" "<<down(caps[q].first*caps[2].first-caps[2*q].second*B(2)/3)<<"\n";
        }
        flint_cleanup();cout<<"verified units 1e-12\n";return 0;
    } catch(const exception& e){cerr<<"REJECT "<<e.what()<<"\n";flint_cleanup();return 1;}
}
