// Single-threaded FLINT/Arb. Reads exact coefficients from the symbolic run.
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_calc.h>
#include <array>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>
using namespace std;
static slong prec;
static int checks, comparisons, integrals;
struct B {
    arb_t t;
    B(slong n=0){arb_init(t);arb_set_si(t,n);}
    B(const B& b){arb_init(t);arb_set(t,b.t);}
    B& operator=(const B& b){arb_set(t,b.t);return *this;}
    ~B(){arb_clear(t);}
};
#define BIN(OP,NAME) B operator OP(const B& a,const B& b){B x; arb_##NAME(x.t,a.t,b.t,prec);return x;}
BIN(+,add)
BIN(-,sub)
BIN(*,mul)
BIN(/,div)
B operator-(const B& b){B a;arb_neg(a.t,b.t);return a;}
B pw(const B& b,int n){B a;arb_pow_ui(a.t,b.t,n,prec);return a;}
B root(const B& b){B a;arb_sqrt(a.t,b.t,prec);return a;}
B ln(const B& b){B a;arb_log(a.t,b.t,prec);return a;}
void show(const B& b){arb_printn(b.t,38,0);}
void require(bool b,const string& name){if(!b)throw runtime_error(name);++checks;}
void zero(const B& b,const string& name){
    B tol(1); arb_mul_2exp_si(tol.t,tol.t,-prec+74);
    require(arb_is_finite(b.t)&&arb_contains_zero(b.t)&&arb_lt(b.t,tol.t)&&arb_gt(b.t,(-tol).t),name);
}
void plusball(const B& b,const string& name){require(arb_is_positive(b.t)&&arb_is_finite(b.t),name);}
struct Term {int l,i,j,u,v,w;slong num,den;};
vector<Term> QQ;
struct Mon {int u,v,w;slong n,d;};
vector<Mon> T,H;
void data(){
    ifstream f("coefficients.dat"),g("density.dat"),h("horizon.dat");
    Term q; Mon m{};
    auto exp_ok=[](int k){return k>=0 && k<=10;};
    while(f>>ws && !f.eof()){
        if(!(f>>q.l>>q.i>>q.j>>q.u>>q.v>>q.w>>q.num>>q.den) ||
           q.l<1 || q.l>5 || q.i<0 || q.i>=4 || q.j<0 || q.j>=4 ||
           !exp_ok(q.u) || !exp_ok(q.v) || !exp_ok(q.w) || q.den<=0)
            throw runtime_error("invalid magnetic data");
        QQ.push_back(q);
    }
    while(g>>ws && !g.eof()){
        if(!(g>>m.u>>m.v>>m.w>>m.n) || m.u<0 || m.u>8 ||
           !exp_ok(m.v) || !exp_ok(m.w)) throw runtime_error("invalid density data");
        T.push_back(m);
    }
    while(h>>ws && !h.eof()){
        if(!(h>>m.v>>m.w>>m.n>>m.d) || !exp_ok(m.v) || !exp_ok(m.w) || m.d<=0)
            throw runtime_error("invalid horizon data");
        H.push_back(m);
    }
    if(QQ.size()!=632||T.size()!=32||H.size()!=5)throw runtime_error("coefficient file");
}
using V=array<B,4>;
void magnetic(B s,B b,B a){
    B p=3*s*b/4;
    for(int l=1;l<=5;l++){
        int N=2*l+1,L=l*(l+1);
        for(int j=0;j<4;j++){
            V y{},u{},q{};
            u[j]=1;
            for(int k=1;k<=N;k++){
                int t=l+1-k,n=t+1;
                V v{};
                for(int i:{0,2}){
                    B f=i?s:b,g=i?b:s;
                    v[i]=((g+f)*n*(n-1)-f*n-2*g)*u[i]+4*(i?p:B(1))*u[i+1]
                         +b*s*(3+(n+1)*(1-n))*y[i];
                    int ix=(i+3)%4;
                    v[i+1]=(g*t*(t+1)+f*t*t)*u[i+1]+L*(i?B(1):p)*u[i]
                         -b*s*(t+1)*(t+1)*y[i+1]+4*a*(i?B(1)/3:p)*(t*u[ix]-g*(t+1)*y[ix]);
                }
                for(auto& c:v)c=-c/(k==N?N:k*(N-k));
                y=u;u=v;
            }
            for(const auto& z:QQ)if(z.l==l&&z.j==j)
                q[z.i]=q[z.i]+pw(b,z.u)*pw(s,z.v)*pw(a,z.w)*z.num/z.den;
            for(int i=0;i<4;i++){
                zero(u[i]-(1-a*a)*q[i],"magnetic resonance");
                ++comparisons;
            }
            if(l==2&&j==0)zero(u[0]+3*pw(b,3)*s*s*(1-a*a)/20,"ww");
        }
    }
}
void ladder(B x){
    B D=x*x-1;
    for(int l=2;l<=10;l++){
        // Generate all derivatives at x from the Taylor series about x=1.
        vector<B> f(l+3);
        B a=1;
        for(int j=0;j<=l;j++){
            B h=a;
            for(int m=0;m<=j;m++){
                f[m]=f[m]+h*pw(x-1,j-m);
                h=h*(j-m);
            }
            a=a*(l-j)*(l+j+1)/(2*(j+1)*(j+1));
        }
        for(int m=0;m<=l;m++){
            B v=D*f[m+2]+2*(m+1)*x*f[m+1];
            zero(v-(l-m)*(l+m+1)*f[m],"return ladder");
            plusball(f[m],"regular Taylor coefficients");
        }
    }
}
// Rational analytic continuation of the tensor density T, polynomial over (r-s)^2.
struct Integrand {array<B,9> a{};B s;};
int integrand(acb_ptr out,const acb_t r,void *arg,slong order,slong p){
    if(order>1)return 1;
    auto& z=*static_cast<Integrand*>(arg);
    acb_t a; acb_init(a);
    acb_sub_arb(a,r,z.s.t,p);
    if(acb_contains_zero(a))acb_indeterminate(out);
    else{
        acb_set_arb(out,z.a[8].t);
        for(int i=7;i>=0;i--){
            acb_mul(out,out,r,p);
            acb_add_arb(out,out,z.a[i].t,p);
        }
        acb_div(out,out,a,p);acb_div(out,out,a,p);
    }
    acb_clear(a);return 0;
}
B quad(Integrand& z,B left,B right){
    acb_t a,b,res; acb_init(a);acb_init(b);acb_init(res);
    acb_set_arb(a,left.t);acb_set_arb(b,right.t);
    mag_t tol;mag_init(tol);mag_set_ui_2exp_si(tol,1,-prec+26);
    acb_calc_integrate_opt_t opt;acb_calc_integrate_opt_init(opt);
    int status=acb_calc_integrate(res,integrand,&z,a,b,prec-26,tol,opt,prec);
    require(status==0&&acb_is_finite(res)&&arb_contains_zero(acb_imagref(res)),"acb integral");
    ++integrals;
    B I;arb_set(I.t,acb_realref(res));
    acb_clear(a);acb_clear(b);acb_clear(res);mag_clear(tol);
    return I;
}
B star(B b,B s){
    return (-65*pw(b,7)-301*pw(b,6)*s-196*pw(b,5)*s*s+140*pw(b,4)*pw(s,3)
          +3745*pw(b,3)*pw(s,4)-315*b*b*pw(s,5)-2520*b*pw(s,6)+420*pw(s,7))/50400;
}
B hole(B b,B s){
    return -s*s*(105*pw(b,5)+490*pw(b,4)*s-1960*pw(b,3)*s*s-2030*b*b*pw(s,3)
                 +2051*b*pw(s,4)+436*pw(s,5))/50400;
}
void dynamics(B s,B b,bool cap){
    Integrand t; t.s=s;
    for(auto m:T)t.a[m.u]=t.a[m.u]+pw(b,m.v)*pw(s,m.w)*m.n/240;
    // Divide the original numerator by (r-s)^2 in ball arithmetic.
    auto z=t.a;
    array<B,7> poly;
    for(int k=8;k>=2;k--){
        poly[k-2]=z[k];
        z[k-1]=z[k-1]+2*s*z[k];
        z[k-2]=z[k-2]-s*s*z[k];
    }
    auto A=[&](B r){B a; for(int k=0;k<=6;k++)a=a+pw(r,k+1)*poly[k]/(k+1);return a;};
    B beta=pw(s,3)*pw(b-s,2)*(b+4*s)*(3*b+2*s)/240;
    B dbl=z[0]+z[1]*s;
    zero(z[1]+2*beta,"residue");
    zero(dbl-pw(s,3)*pw(s-b,3)*pw(b+2*s,2)/240,"double pole");
    B hor;
    for(auto m:H)hor=hor+pw(b,m.v)*pw(s,m.w)*m.n/m.d;
    B S=star(b,s),F=hole(b,s),M=(b+2*s)/4;
    zero((A(b)-dbl/(b-s))/2-S,"cap expression");
    zero((A(s)+hor)/2-F,"hole expression");
    zero(S-F+pw(b-s,3)*(65*pw(b,4)+496*pw(b,3)*s+1384*b*b*s*s+2099*b*pw(s,3)+856*pw(s,4))/50400,"difference");
    B left=cap?b:s+B(1)/2,right=left+1;
    B integ=quad(t,left,right);
    zero(integ-(A(right)-A(left)-2*beta*ln((right-s)/(left-s))-dbl/(right-s)+dbl/(left-s)),"quadrature");
    if(cap){
        plusball(F-S,"sign");
        B v=(S+beta*ln(b/(b-s)))/(2*pw(M,7));
        zero(((A(right)-integ-dbl/(right-s))/2-beta*ln((right-s)/b))/(2*pw(M,7))-v,"cap quadrature FP");
        cout<<"star s=";show(s);cout<<" c(mu=b)=";show(v);cout<<" split=";show(S-F);cout<<"\n";
        if(arb_is_zero(s.t))zero(v+B(3328)/315,"bubble");
    }else{
        B gamma=root(pw(s,3))*root(pw(s-b,5))*(b+4*s)*(3*b+2*s)/240;
        plusball(gamma,"absorptive sign");zero(beta-gamma*root(pw(s,3)/(s-b)),"ingoing");
        cout<<"string b=";show(b);cout<<" FP=";show(F);cout<<" ImK/omega=";show(gamma);cout<<"\n";
        if(arb_is_zero(b.t)){
            zero(gamma/(6*pw(M,6))-B(16)/45,"heating");
            zero(gamma/(2*pw(M,6))-B(16)/15,"lag");
            zero(F/(2*pw(M,7))+B(872)/1575,"finite");
        }
    }
}
void spin(B b){
    B s=1,ab=B(1)/32,as_=ab*root(s/b),om=-ab/(b*b),M=(b+2*s)/4;
    B J=s*as_/2,alpha2=ab*ab*(b-s)/b;
    B k=alpha2*M*M/(J*J);
    plusball(k,"quad sign");
    zero(k-(b-s)*pw(b+2*s,2)/(4*pw(s,3)),"quadrupole");
    zero(J+pw(root(s*b),3)*om/2,"twist");
    for(B a:{B(0),B(1),B(-1),B(2)/3}){
        B p=root(3*b*s)/2;
        B ja=a*pw(root(s*b),3)*om/2;
        zero(3*ja/p-4*a*p*p*om/root(3),"spin first integral");
        if(arb_is_zero(a.t))zero(ja,"pure EM");
    }
    cout<<"b/s=";show(b);cout<<" kappa=";show(k);cout<<"\n";
}
#include "quad.hpp"
int main() try {
    flint_set_num_threads(1);
    data();
    cout<<"FLINT "<<FLINT_VERSION<<" 1 thread\n";
    for(slong bits:{256,512}){
        checks=comparisons=integrals=0;prec=bits;
        cout<<"precision "<<prec<<"\n";
        parity();
        for(B x:{B(1),B(5)/4,B(7)/3})ladder(x);
        for(B s:{B(1)/3,B(3)/5,B(2)})for(B a:{B(0),B(1),B(-1),B(1)/2,B(-3)/2})magnetic(s,1,a);
        for(int j:{0,2,4,5,6,7,8,9})dynamics(B(j)/10,1,true);
        for(int j:{0,3,7,9})dynamics(1,B(j)/10,false);
        for(B b:{B(11)/10,B(5)/4,B(3)/2,B(7)/4,B(2)})spin(b);
        if(checks!=4246 || comparisons!=1200 || integrals!=12)throw runtime_error("coverage");
        cout<<"PASS tests="<<checks<<" magnetic="<<comparisons
            <<" quadratures="<<integrals<<" precision="<<prec<<"\n";
    }
    flint_cleanup();
    return 0;
} catch(const std::exception& e) {
    std::cerr << "FAIL " << e.what() << "\n";
    return 1;
}
