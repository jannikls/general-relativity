#ifdef NDEBUG
#error "Verification requires enabled assertions"
#endif
// Second FLINT route. Work directly in Z[t] with no matrix inverse.
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_mat.h>
#include <flint/flint.h>
#include <iostream>
#include <string>
int main() {
    flint_set_num_threads(1);
    std::string id;
    int records=0,coeffs=0,n,m;
    fmpz_t z; fmpz_init(z);
    fmpz_poly_t actual,want;
    fmpz_poly_init(actual); fmpz_poly_init(want);
    while(std::cin>>id){
        if(!(std::cin>>n>>m) || n<1 || n>21 || m<1 || m>n+1) return 1;
        fmpz_poly_mat_t mat;
        fmpz_poly_mat_init(mat,n,n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            long a,b;
            if(!(std::cin>>a>>b)) return 2;
            auto p=fmpz_poly_mat_entry(mat,i,j);
            fmpz_poly_set_coeff_si(p,0,a);
            fmpz_poly_set_coeff_si(p,1,b);
        }
        fmpz_poly_mat_det(actual,mat);
        fmpz_poly_zero(want);
        for(int k=0;k<m;k++){
            std::string val;
            if(!(std::cin>>val) || fmpz_set_str(z,val.c_str(),10)!=0) return 3;
            fmpz_poly_set_coeff_fmpz(want,k,z);
        }
        if(!fmpz_poly_equal(actual,want)||fmpz_poly_degree(actual)!=m-1) return 4;
        std::cout << id << " Z[t] deg=" << m-1 << " OK\n";
        records++;coeffs+=n+1; fmpz_poly_mat_clear(mat);
    }
    if(!std::cin.eof() || records!=45) return 5;
    fmpz_clear(z);fmpz_poly_clear(want);fmpz_poly_clear(actual);
    std::cout << FLINT_VERSION << " " << records << " polynomial determinants " << coeffs << " slots through n\n";
    flint_cleanup();
}
