/* One thread. Standard Arb determinants, no integer matrix rank oracle. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/fmpz_mat.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
static void require_test(int pass, const char *label) {
    if (!pass) { fprintf(stderr,"failure %s\n",label); exit(1); }
}
static void number(FILE *file, arb_t val, slong p, fmpz_t z) {
    require_test(fmpz_fread(file,z)>0,"read");
    arb_set_fmpz(val,z);
    arb_set_round(val,val,p);
}
static void check(const char *file,slong p) {
    FILE *f=fopen(file,"r"); require_test(f!=NULL,"open");
    arb_t y,ex,t,prod,pi,loop,factor;
    arb_init(y); arb_init(ex); arb_init(t); arb_init(prod); arb_init(pi); arb_init(loop); arb_init(factor);
    arb_one(prod);
    char id[128]; int n,count=0,volumes=0,maxdim=0;
    slong acc=p;
    char seen[237][128];
    fmpz_t exact, claimed;
    fmpz_init(exact); fmpz_init(claimed);
    while (fscanf(f,"%127s",id)==1) {
        require_test(count<237 && fscanf(f,"%d",&n)==1 && n>0 && n<=22,id);
        for (int k=0;k<count;k++) require_test(strcmp(id,seen[k])!=0,id);
        strcpy(seen[count],id);
        number(f,ex,p,claimed);
        arb_mat_t A; arb_mat_init(A,n,n);
        fmpz_mat_t Z; fmpz_mat_init(Z,n,n);
        for (int i=0;i<n;++i) for (int j=0;j<n;++j)
            number(f,arb_mat_entry(A,i,j),p,fmpz_mat_entry(Z,i,j));
        /* Ball overlap alone need not detect a one-unit error in a large integer. */
        fmpz_mat_det(exact,Z);
        require_test(fmpz_equal(exact,claimed),id);
        fmpz_mat_clear(Z);
        arb_mat_det(y,A,p);
        require_test(!arb_contains_zero(y) && arb_contains_fmpz(y,claimed),id);
        arb_div(t,y,ex,p);
        require_test(arb_contains_si(t,1) && arb_rel_accuracy_bits(t)>p/2,id);
        if(arb_rel_accuracy_bits(t)<acc) acc=arb_rel_accuracy_bits(t);
        if(!strncmp(id,"volume",6)) { arb_mul(prod,prod,y,p); ++volumes; }
        if(n>maxdim) maxdim=n;
        ++count;
        arb_mat_clear(A);
    }
    require_test(feof(f) && !ferror(f) && volumes==15 && count==237,"coverage");
    fmpz_clear(exact); fmpz_clear(claimed);
    fclose(f);
    require_test(!arb_set_str(factor,"14947574057792078298461958843283506462720000000",p),"constant");
    require_test(arb_is_positive(prod) && arb_overlaps(prod,factor),"F");
    arb_const_pi(pi,p); arb_mul_ui(loop,pi,3,p);
    require_test(arb_is_positive(loop),"area");
    printf("precision=%ld nonzero=%d maxdim=%d min_ratio_bits=%ld volumes=%d F=",(long)p,count,maxdim,(long)acc,volumes);
    arb_printn(prod,50,0); printf(" cubic_scale="); arb_printn(loop,p==256?65:135,0); printf("\n");
    arb_clear(y); arb_clear(ex); arb_clear(t); arb_clear(prod); arb_clear(pi); arb_clear(loop); arb_clear(factor);
}
int main(int argc,char **argv) {
    if(argc!=2) return 2;
    flint_set_num_threads(1);
    printf("FLINT %s threads %d\n",FLINT_VERSION,flint_get_num_threads());
    check(argv[1],256); check(argv[1],512);
    flint_cleanup(); return 0;
}
