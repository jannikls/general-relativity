#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/fmpq.h>
#include <flint/flint.h>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <string>
#include <stdexcept>
#include <algorithm>
using std::string;
using std::vector;
using std::array;
using std::to_string;
int prec;
void check(bool c,const string& msg){if(!c)throw std::runtime_error(msg);}
struct R {
    arb_t x;
    R(long i=0){arb_init(x);arb_set_si(x,i);}
    R(const R& b){arb_init(x);arb_set(x,b.x);}
    R(R&& b) noexcept {arb_init(x);arb_swap(x,b.x);}
    R& operator=(R b){arb_swap(x,b.x);return *this;}
    ~R(){arb_clear(x);}
    R& operator+=(const R& a){arb_add(x,x,a.x,prec);return *this;}
    R& operator*=(const R& a){arb_mul(x,x,a.x,prec);return *this;}
};
#define BIN(OP,F) R operator OP(const R& a,const R& b){R r;F(r.x,a.x,b.x,prec);return r;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
#define UNARY(NAME,F) R NAME(const R& a){R r;F(r.x,a.x,prec);return r;}
UNARY(sqrroot,arb_sqrt) UNARY(logR,arb_log) UNARY(cp,arb_cos_pi) UNARY(sp,arb_sin_pi)
R sq(const R& a){return a*a;}
R Q(long a,long b){return R(a)/b;}
R rational(const string& s){
    fmpq_t f;fmpq_init(f);check(fmpq_set_str(f,s.c_str(),10)==0,"parse");
    R r;arb_set_fmpq(r.x,f,prec);fmpq_clear(f);return r;
}
void emit(const string& s,const R& a){
    check(arb_is_finite(a.x)&& (arb_is_exact(a.x)||arb_rel_accuracy_bits(a.x)>prec/3||
           mag_cmp_2exp_si(arb_radref(a.x),-prec/3)<0),s);
    char* t=arb_get_str(a.x,prec==256?54:115,ARB_STR_MORE);
    std::cout<<s<<"\t"<<t<<std::endl;flint_free(t);
}
void equalR(const R&a,const R&b){check(arb_overlaps(a.x,b.x),"nonoverlap");}
void positive(const R&a){check(arb_is_positive(a.x),"positivity");}
void magnetic(){
    R pi;arb_const_pi(pi.x,prec);
    for(int N:{2,3}){
        string s="SU"+to_string(N);
        emit(s+".m0_over_g2",N/(2*pi));
        for(int m:{32,256,2048}){
            // g^2=1, full lengths X=Y=24, m intervals on half the x circle.
            R a=N/(2*pi),delta=a*N/(12*m),E,u,v;
            for(int j=1;j<=m;j++){
                R k=2*Q(m,12)*sp(Q(j,2*m));
                R f=sqrroot(sq(a)+sq(k)),g=sqrroot(sq(a)+sq(k)-delta);
                if(j==1){u=g;v=f;}
                E+=(N*N-1)*(f-g)/2;
            }
            positive(2*u-E);
            emit(s+".strip."+to_string(m)+".lower",2*u-E);
            emit(s+".strip."+to_string(m)+".upper",2*v+E);
        }
        emit(s+".strip.limit",2*sqrroot(sq(N/(2*pi))+sq(pi/12)));
        for(int l:{4,8})emit(s+".checker."+to_string(l),cp(Q(2,N))*(l*l)/2);
    }
    auto hess=[](int a,int b){
        R h,j;
        for(int k=0;k<32;k++){
            R y=Q(k,16),v=5*cp(y)+2*cp(3*y),z=0-5*sp(y)-6*sp(3*y);
            R w=a+b*cp(2*y),r=(-2*b)*sp(2*y),s=(-4*b)*cp(2*y);
            h+=sq(w*z)+4*w*r*v*z+sq(s-w*sq(v));j+=sq(r)+sq(w*v);
        }
        return std::pair<R,R>(h/32,j/32);
    };
    R A=hess(1,0).first,B=hess(0,1).first,H=hess(1,-1).first;
    R off=(A+B-H)/2,rad=sqrroot(sq(A-2*B)+8*sq(off));
    equalR(H,Q(-341,32));equalR(hess(1,-1).second,Q(15,4));
    emit("H.A",A);emit("H.B",B);emit("H.cross",off);emit("H.witness",H);
    emit("H.sigma",hess(1,-1).second);
    emit("H.low",(A+2*B-rad)/2);emit("H.high",(A+2*B+rad)/2);
    positive(rad-A-2*B);
}
struct Mat {
    arb_mat_t x;
    Mat(int n,int m){arb_mat_init(x,n,m);}
    Mat(const Mat&)=delete;
    ~Mat(){arb_mat_clear(x);}
    arb_ptr e(int i,int j){return arb_mat_entry(x,i,j);}
    void add(int i,int j,const R& v){arb_add(e(i,j),e(i,j),v.x,prec);}
    R get(int i,int j){R r;arb_set(r.x,e(i,j));return r;}
};
struct Row {int e[4],a[4];};
void block(){
    std::ifstream in("cases.dat");string id;
    int n,m,count=0;
    while(in>>id>>n>>m){
        count++;
        array<R,7> cert;
        for(auto& q:cert){string s;in>>s;q=rational(s);}
        Mat K(n,n),P(n,n),rhs(n,1),v(n,1),D(n,n),W(n,n);
        vector<Row> rows(m);
        const int s[]={1,1,-1,-1};
        for(auto& row:rows){
            int f=0;
            for(int j=0;j<4;j++){
                in>>row.e[j]>>row.a[j];check(in.good()&&row.e[j]>=-1&&row.e[j]<n,"case");
                f+=s[j]*row.a[j];
            }
            for(int j=0;j<4;j++)if(row.e[j]>=0){
                rhs.add(row.e[j],0,-s[j]*f);
                for(int k=0;k<4;k++)if(row.e[k]>=0)K.add(row.e[j],row.e[k],s[j]*s[k]);
            }
        }
        R det;arb_mat_det(det.x,K.x,prec);positive(det);equalR(det,cert[3]);
        check(arb_mat_inv(P.x,K.x,prec),"inverse");
        arb_mat_mul(v.x,P.x,rhs.x,prec);
        R tree,T,Z;
        for(auto& row:rows){
            R f;R c[4];
            for(int j=0;j<4;j++){
                R y=row.e[j]<0?R(row.a[j]):v.get(row.e[j],0);
                c[j]=s[j]==1?f:f-y;f+=s[j]*y;
            }
            tree+=sq(f);
            for(int j=0;j<4;j++)for(int k=0;k<4;k++){
                int a=row.e[j],b=row.e[k];
                if(a<0||b<0)continue;
                int g=s[j]*s[k];R p=g*P.get(b,a);
                R u=c[j]-c[k]+(j<k?1:-1)*f/2;
                if(j!=k)D.add(a,b,g*u);
                T+=p*sq(f);Z+=p*(0-sq(u));
            }
        }
        arb_mat_mul(W.x,P.x,D.x,prec);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            arb_addmul(Z.x,W.e(i,j),W.e(j,i),prec);
        equalR(tree,cert[0]);equalR(T,cert[1]);equalR(Z,cert[2]);
        emit(id+".logdet",logR(det));emit(id+".tree",tree);
        emit(id+".C",T);emit(id+".Z",Z);
        R norm=arb_is_zero(cert[4].x)?R(n/14):cert[4];
        for(int N:{2,3}){
            R k=(N*N*Z-(N*N-2)*T/4)/norm;
            equalR(k,cert[N+3]);emit(id+".SU"+to_string(N),k);
        }
    }
    check(count==8,"cases count");
}
// T_a(1+lambda/2), all lengths are powers of two.
R cheb(R x,int a){
    for(;a>1;a/=2){check(a%2==0,"length");x=2*sq(x)-1;}
    return x;
}
R freq(int b,int j,R h){return 1-cp((2*j+h)/b);}
R logK(int a,int b){
    R r=a*a;
    for(int j=0;j<=b/2;j++)for(int k=0;k<=b/2;k++)if(j||k){
        R y=2*(cheb(1+freq(b,j,0)+freq(b,k,0),a)-1);
        if(j>0&&j<b/2)y=sq(y);
        if(k>0&&k<b/2)y=sq(y);
        r*=y;
    }
    return logR(r);
}
#include "toron.hpp"
int main(int argc,char**argv){
    if(argc!=2)return 2;
    prec=std::stoi(argv[1]);check(prec==256||prec==512,"precision");
    std::cerr<<"FLINT "<<FLINT_VERSION<<" prec="<<prec<<std::endl;
    magnetic();toron();block();
    flint_cleanup_master();return 0;
}
