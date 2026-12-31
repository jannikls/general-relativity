/* Determinant over the integers using the host FLINT. */
#ifdef NDEBUG
#error "Verification requires active assertions"
#endif
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <stdio.h>
#include <assert.h>
int main(void){
    int n;
    assert(scanf("%d",&n)==1 && n>0);
    flint_set_num_threads(1);
    fmpz_mat_t A; fmpz_t z;
    fmpz_mat_init(A,n,n); fmpz_init(z);
    char buf[8192];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        assert(scanf("%8191s",buf)==1);
        assert(fmpz_set_str(fmpz_mat_entry(A,i,j),buf,10)==0);
    }
    fmpz_mat_det(z,A);
    fmpz_print(z);puts("");
    fmpz_clear(z);fmpz_mat_clear(A);flint_cleanup();
    return 0;
}
