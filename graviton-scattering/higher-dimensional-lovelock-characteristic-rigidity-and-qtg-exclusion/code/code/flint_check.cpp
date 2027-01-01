#ifdef NDEBUG
#error "Verification requires enabled assertions"
#endif
// Independent comparison of all coefficients via FLINT over Q. Read integer
// pencils and rational ratio coefficients as whitespace-delimited tokens.
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/flint.h>
#include "cases.hpp"
#include <iostream>
#include <string>
void read_q(fmpq* x) {
    std::string s; std::cin >> s;
    if (!std::cin || fmpq_set_str(x,s.c_str(),10)) std::abort();
    if(fmpz_is_zero(fmpq_denref(x))) std::abort();
    fmpq_canonicalise(x);
}
int main() {
    flint_set_num_threads(1);
    std::string name;
    int n,m,step,d,count=0,positions=0;
    while(std::cin>>name) {
        if(!(std::cin>>n>>m>>step>>d) || !valid_case(name,n,m,step,d)) return 6;
        fmpq_mat_t a,b,u,v;
        for(auto x:{a,b,u,v}) fmpq_mat_init(x,n,n);
        for(auto x:{a,b}) for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            read_q(fmpq_mat_entry(x,i,j));
        if(!fmpq_mat_inv(u,a)) return 2;
        fmpq_mat_mul(v,u,b);
        fmpq_poly_t p; fmpq_poly_init(p);
        fmpq_mat_charpoly(p,v);
        fmpq_t x,y; fmpq_init(x); fmpq_init(y);
        int k=-1;
        for(int i=0;i<=n;++i) {
            fmpq_poly_get_coeff_fmpq(x,p,n-i);
            if(i%2) fmpq_neg(x,x);
            if(!fmpq_is_zero(x)) k=i;
            if(i<m) read_q(y); else fmpq_zero(y);
            if(!fmpq_equal(x,y)) return 3;
        }
        if(k!=m-1 || n*2!=d*(d-1)) return 4;
        std::cout<<name<<" charpoly OK n="<<n<<" degree="<<k<<" data="<<2*n-2*d+k*step<<"\n";
        fmpq_clear(x); fmpq_clear(y); fmpq_poly_clear(p);
        for(auto z:{a,b,u,v}) fmpq_mat_clear(z);
        count++; positions+=n+1;
    }
    if(std::cin.bad() || !std::cin.eof() || count!=45 || positions!=675) return 5;
    std::cout<<"PASS "<<count<<" pencils, "<<positions<<" coefficients, FLINT "<<FLINT_VERSION<<"\n";
    flint_cleanup();
}
