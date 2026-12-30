// h-adic arithmetic. v is the lowest known power, cut is the first unknown.
// Even cancellations to zero retain an error bound.
#include <algorithm>
#include <array>
#include <vector>
#include <map>
#include <set>
#include <cassert>
#include <ctime>
#include <iostream>
#include <sstream>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
using namespace std;
constexpr int cap=14,inf=10000;
struct Q {
    fmpq_poly_t a;
    int v=inf,cut=inf;
    Q(long n=0){fmpq_poly_init(a);if(n){v=0;fmpq_poly_set_si(a,n);}}
    Q(const Q& x):Q(){*this=x;}
    Q(Q&& x) noexcept:Q(){swapwith(x);}
    void swapwith(Q& x){fmpq_poly_swap(a,x.a);swap(v,x.v);swap(cut,x.cut);}
    Q& operator=(const Q& x){v=x.v;cut=x.cut;fmpq_poly_set(a,x.a);return *this;}
    Q& operator=(Q&& x) noexcept {swapwith(x);return *this;}
    ~Q(){fmpq_poly_clear(a);}
    bool zero()const{return v>=cut;}
    void trim(){
        if(v<cut) fmpq_poly_truncate(a,cut-v);
        if(v>=cut||fmpq_poly_is_zero(a)){v=cut;fmpq_poly_zero(a);return;}
        int n=0;while(fmpz_is_zero(a->coeffs+n)) ++n;
        if(n){v+=n;fmpq_poly_shift_right(a,a,n);}
    }
    Q coeff(int i)const{
        if(i>=cut){cerr<<"insufficient precision "<<cut<<" reading "<<i<<endl;abort();}
        Q r;
        if(i>=v){fmpq_t u;fmpq_init(u);fmpq_poly_get_coeff_fmpq(u,a,i-v);
            if(!fmpq_is_zero(u)){r.v=0;fmpq_poly_set_fmpq(r.a,u);}
            fmpq_clear(u);}
        return r;
    }
    string str(int i=0)const{
        Q x=coeff(i); if(x.zero())return "0";
        fmpq_t q;fmpq_init(q);fmpq_poly_get_coeff_fmpq(q,x.a,0);
        char *s=fmpq_get_str(nullptr,10,q);string r(s);flint_free(s);fmpq_clear(q);return r;
    }
    Q operator-()const{Q r(*this);fmpq_poly_neg(r.a,a);return r;}
    Q& operator+=(const Q& x){
        if(x.v>=cut)return *this;
        if(v>=x.cut)return *this=x;
        cut=min(cut,x.cut);
        if(x.zero()){trim();return *this;}
        if(v>x.v){fmpq_poly_shift_left(a,a,v-x.v);v=x.v;}
        if(x.v==v)fmpq_poly_add(a,a,x.a);
        else{Q t; fmpq_poly_shift_left(t.a,x.a,x.v-v);fmpq_poly_add(a,a,t.a);}
        trim();return *this;
    }
    friend Q operator+(Q l,const Q& r){l+=r;return l;}
    friend Q operator-(Q l,const Q& r){l+=-r;return l;}
    friend Q operator*(const Q& l,const Q& r){
        Q p;if(l.v==inf||r.v==inf)return p;
        p.cut=min({l.cut+r.v,r.cut+l.v,cap});p.v=min(p.cut,l.v+r.v);
        if(p.v<p.cut) fmpq_poly_mullow(p.a,l.a,r.a,p.cut-p.v);
        return p;
    }
    Q inv() const {
        assert(!zero());
        Q p;p.v=-v;p.cut=min(cap,cut-2*v);
        assert(p.cut>p.v);
        fmpq_poly_inv_series(p.a,a,p.cut-p.v);return p;
    }
    friend Q operator/(const Q& l,const Q& r){return l*r.inv();}
};
using Vec=vector<Q>;using Mat=vector<Vec>;
Q eps(){Q h(1);h.v=1;return h;}
const Q h=eps(),s=h+1,k=1+1/s;
Q moment(int d){Q v=1;for(int i=1;i<=d;i++)v=v*(2*i)/(2*i+s);return v;}
Q power(Q x,int n){Q p=1;while(n-->0)p=p*x;return p;}
Vec solve(Mat A,Vec b,bool homogeneousFree){
    int m=b.size(),n=A.at(0).size(),r=0;
    Mat old=A;Vec rhs=b;vector<int> piv;
    for(int j=0;j<n;j++){
        int i=r;for(int u=r;u<m;u++)if(A[u][j].v<A[i][j].v)i=u;
        if(A[i][j].zero()){
            assert(homogeneousFree&&A[i][j].cut>=3);continue;
        }
        swap(A[r],A[i]);swap(b[r],b[i]);Q q=A[r][j].inv();
        for(int t=j+1;t<n;t++)A[r][t]=A[r][t]*q;
        b[r]=b[r]*q;
        for(int u=r+1;u<m;u++){
            const Q& x=A[u][j];
            if(x.v==inf)continue;
            for(int t=j+1;t<n;t++)A[u][t]+=-(x*A[r][t]);
            b[u]+=-(x*b[r]);
        }
        piv.push_back(j);r++;
    }
    Vec x(n);
    while(r--){
        Q y=b[r];for(int j=piv[r]+1;j<n;j++)y+=-(A[r][j]*x[j]);x[piv[r]]=y;
    }
    for(int i=0;i<m;i++){
        Q err=-rhs[i];for(int j=0;j<n;j++)err+=old[i][j]*x[j];
        if(err.v<2){cerr<<"residual "<<i<<"/"<<m<<" order "<<err.v<<" cut "<<err.cut<<endl;abort();}
    }
    return x;
}
