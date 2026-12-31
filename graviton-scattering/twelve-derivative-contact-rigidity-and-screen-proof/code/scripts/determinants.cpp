// Independently read a line-oriented signed matrix list. Bareiss over GMP, then Arb.
#include <gmpxx.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <vector>
#include <set>
#include <sstream>
#include <algorithm>
#include <stdexcept>
using namespace std;
void demand(bool ok){ if (!ok) throw runtime_error("invalid determinant record"); }
using Matrix=vector<vector<mpz_class>>;
mpz_class bareiss(Matrix a){
    int n=a.size(),sign=1;
    mpz_class prior=1;
    for(int j=0;j<n-1;j++){
        int i=j;
        while(i<n && a[i][j]==0) ++i;
        demand(i<n);
        if(i!=j){swap(a[i],a[j]); sign=-sign;}
        for(i=j+1;i<n;i++) for(int l=j+1;l<n;l++){
            mpz_class t=a[i][l]*a[j][j]-a[i][j]*a[j][l];
            demand(t%prior==0);
            a[i][l]=t/prior;
        }
        prior=a[j][j];
    }
    return sign*a.back().back();
}
int main(){
    flint_set_num_threads(1);
    cout<<"FLINT "<<FLINT_VERSION<<" threads "<<flint_get_num_threads()<<'\n';
    ifstream in("evidence/minors.txt");set<string> names;string line,k,extra;
    long lo[2]={256,512};
    while(getline(in,line)){
        int n;mpz_class d;istringstream h(line);
        demand(bool(h>>k>>n>>d)&&!(h>>extra)&&names.insert(k).second&&d!=0&&n>=1&&n<=12);
        Matrix a(n,vector<mpz_class>(n));
        for(auto &row:a){
            demand(bool(getline(in,line)));istringstream s(line);
            for(auto &v:row)demand(bool(s>>v));
            demand(!(s>>extra));
        }
        demand(bareiss(a)==d);
        cout<<k<<" exact "<<(d<0?'-':'+')<<" bits "<<mpz_sizeinbase(d.get_mpz_t(),2);
        arb_mat_t b; arb_mat_init(b,n,n);
        fmpz_t z; fmpz_init(z);
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            fmpz_set_mpz(z,a[i][j].get_mpz_t());arb_set_fmpz(arb_mat_entry(b,i,j),z);
        }
        fmpz_set_mpz(z,d.get_mpz_t());
        arb_t t;arb_init(t);
        for(int i=0;i<2;++i){
            int p=256<<i;
            arb_mat_det(t,b,p);
            demand(arb_is_finite(t)&&arb_contains_fmpz(t,z)&&!arb_contains_zero(t));
            arb_div_fmpz(t,t,z,p);
            long bits=arb_rel_accuracy_bits(t);
            demand(arb_contains_si(t,1)&&bits>p/2);
            lo[i]=min(lo[i],bits);
            cout<<" p"<<p<<" "<<bits;
        }
        cout<<'\n';arb_clear(t);fmpz_clear(z);arb_mat_clear(b);
    }
    demand(in.eof()&&names.size()==118);
    cout<<"PASS 118 exact 236 balls min bits "<<lo[0]<<" "<<lo[1]<<'\n';
    flint_cleanup();
}
