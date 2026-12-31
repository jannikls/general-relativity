/* One thread, read exact signed reference into fmpz; test containment, not overlap. */
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/fmpz.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/fmpz_mat.h>
#define CHECK(e) do { if(!(e)){fprintf(stderr,"failed at line %d\n",__LINE__);exit(1);} } while(0)
/* Pin the ordered label/size inventory. Byte integrity of the full
   dataset is checked separately by replay.sh against SHA256SUMS. */
static const char *const inventory[]={
  "10_4_0_basis 1", "10_4_0_stat4 1", "10_4_2_basis 1", "10_4_2_stat4 1",
  "10_5_0_basis 1", "10_5_0_stat4 1", "10_5_2_basis 1", "10_5_2_stat4 1",
  "12_4_0_basis 2", "12_4_0_stat4 2", "12_4_1_basis 1", "12_4_1_stat4 1",
  "12_4_2_basis 2", "12_4_2_stat4 2", "12_5_0_basis 1", "12_5_0_stat4 1",
  "12_5_2_basis 1", "12_5_2_stat4 1", "12_5_2_stat5 1", "12_6_0_basis 2",
  "12_6_0_stat4 2", "12_6_0_free4 2", "12_6_2_basis 1", "12_6_2_stat4 1",
  "12_6_2_free4 1", "12_6_3_basis 1", "12_6_3_stat4 1", "12_6_3_free4 1",
  "14_4_0_basis 1", "14_4_0_stat4 1", "14_4_0_stat5 1", "14_4_2_basis 2",
  "14_4_2_stat4 2", "14_4_2_stat5 2", "14_5_0_basis 3", "14_5_0_stat4 3",
  "14_5_0_stat5 2", "14_5_0_free4 3", "14_5_0_free5 2", "14_5_1_basis 2",
  "14_5_1_stat4 2", "14_5_1_stat5 2", "14_5_2_basis 6", "14_5_2_stat4 6",
  "14_5_2_stat5 6", "14_6_0_basis 2", "14_6_0_stat4 2", "14_6_0_free4 2",
  "14_6_2_basis 3", "14_6_2_stat4 3", "14_6_2_stat5 3", "14_6_2_free4 3",
  "14_6_2_free5 3", "14_6_3_basis 1", "14_6_3_stat4 1", "14_6_3_stat5 1",
  "14_6_3_free4 1", "14_6_3_free5 1", "14_7_0_basis 1", "14_7_0_stat4 1",
  "14_7_2_basis 1", "14_7_2_stat4 1", "14_7_3_basis 1", "14_7_3_stat4 1",
  "16_4_0_basis 2", "16_4_0_stat4 2", "16_4_0_stat5 2", "16_4_1_basis 1",
  "16_4_1_stat4 1", "16_4_1_stat5 1", "16_4_2_basis 3", "16_4_2_stat4 3",
  "16_4_2_stat5 3", "16_5_0_basis 4", "16_5_0_stat4 4", "16_5_0_stat5 4",
  "16_5_1_basis 5", "16_5_1_stat4 5", "16_5_1_stat5 5", "16_5_2_basis 9",
  "16_5_2_stat4 9", "16_5_2_stat5 9", "8_4_0_basis 1", "8_4_0_stat3 1",
  "8_4_0_stat4 1", "8_4_2_basis 1", "8_4_2_stat3 1", "8_4_2_stat4 1",
  "F_generic_6 7", "F_generic_12 7", "F_generic_16 7", "F_generic_17 7",
  "F_generic_18 7", "F_cross_6 7", "F_cross_12 7", "F_cross_16 7",
  "F_cross_17 7", "F_cross_18 7", "F_pp22_6 7", "F_pp22_12 7",
  "F_pp22_16 7", "F_pp22_17 5", "F_pp22_18 5", "vol_0 4",
  "vol_1 4", "vol_2 4", "vol_3 4", "vol_4 4",
  "vol_5 4", "vol_6 4", "vol_7 4", "vol_8 4",
  "vol_9 4", "vol_10 4", "vol_11 4", "vol_12 4",
  "vol_13 4", "vol_14 4",
};
static void read_line(FILE *f,char *buf,int size){
  CHECK(fgets(buf,size,f));
  size_t len=strlen(buf);
  CHECK(len && buf[len-1]=='\n');
  buf[len-1]=0;
}
static void integer(char *token,fmpz_t z){
  CHECK(token);
  const char *p=token+(*token=='-');
  CHECK(*p && strspn(p,"0123456789")==strlen(p));
  CHECK(fmpz_set_str(z,token,10)==0);
}
int main(int argc,char **argv){
  CHECK(argc==2);
  flint_set_num_threads(1);
  printf("FLINT %s threads %d\n",FLINT_VERSION,flint_get_num_threads());
  for(slong prec=256;prec<=512;prec*=2){
    FILE *f=fopen(argv[1],"r"); CHECK(f);
    fmpz_t z,ref,sum; fmpz_init(sum); fmpz_init(z);fmpz_init(ref);
    arb_t d,r;arb_init(d);arb_init(r);
    int n,count=0;slong low=prec;
    char key[96],line[4096];
    CHECK(sizeof(inventory)/sizeof(inventory[0])==118);
    for(;count<118;count++){
      read_line(f,line,sizeof(line));
      const char *id=inventory[count];
      size_t prefix=strlen(id);
      CHECK(!strncmp(line,id,prefix) && line[prefix]==' ');
      CHECK(sscanf(id,"%95s%d",key,&n)==2 && n>=1 && n<=12);
      integer(line+prefix+1,ref);
      CHECK(!fmpz_is_zero(ref));
      arb_mat_t A;arb_mat_init(A,n,n);
      fmpz_mat_t exact;fmpz_mat_init(exact,n,n);
      for(int i=0;i<n;++i){
        read_line(f,line,sizeof(line));
        char *token=strtok(line," ");
        for(int j=0;j<n;++j){
          integer(token,z);
          fmpz_add(sum,sum,z);
          fmpz_set(fmpz_mat_entry(exact,i,j),z);
          arb_set_fmpz(arb_mat_entry(A,i,j),z);
          token=strtok(NULL," ");
        }
        CHECK(!token);
      }
      /* An interval can enclose many consecutive integers. */
      fmpz_mat_det(z,exact);
      CHECK(fmpz_equal(z,ref));
      fmpz_mat_clear(exact);
      arb_mat_det(d,A,prec);
      CHECK(!arb_contains_zero(d) && arb_contains_fmpz(d,ref));
      arb_div_fmpz(r,d,ref,prec);
      slong bits=arb_rel_accuracy_bits(r);
      CHECK(arb_contains_si(r,1) && bits>prec/2);
      low=FLINT_MIN(low,bits);
      printf("%ld %s dim=%d sign=%c ratio=",(long)prec,key,n,arb_is_positive(d)?'+':'-');
      arb_printn(r,prec==256?76:153,0);putchar('\n');
      arb_mat_clear(A);
    }
    CHECK(fgetc(f)==EOF && feof(f) && !ferror(f) && count==118);
    /* Single-entry check even if its cofactor is zero. */
    CHECK(fmpz_set_str(z,"-508637841515824052802230534054778069519476816702528159272559734586980163403606545023433109626698150540921759778154",10)==0 && fmpz_equal(z,sum));
    fmpz_clear(sum);
    printf("PASS %ld bits, %d signed nonzero enclosures, minimum accuracy %ld bits\n",(long)prec,count,(long)low);
    fclose(f);arb_clear(d);arb_clear(r);fmpz_clear(z);fmpz_clear(ref);
  }
  flint_cleanup();return 0;
}
