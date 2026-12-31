// Compare the actual central ground-state mass with the archived substitution.
#include "integrate.hpp"
int main(int argc,char**argv){
 init(argc,argv);
 FILE*f=fopen(angularName().c_str(),"rb");
 check(f&&fread(angles.data(),sizeof(Record),AC+AR,f)==AC+AR&&!fclose(f),"angular file");
 A y=q(1,2),p=pow(y,3),t=sq(p)/4,xi=12,b=p*xi;
 A z=b/y,old=b*sqrt(y);
 check(arb_equal(z.a,A(3).a)&&arb_is_zero(((t-sq(p)/4)/sq(y)).a),"coordinate");
 // alpha=0 belongs to both closed slabs. Use the hull of both records.
 auto u=densities(0,Range{699,700,-z,z}),v=densities(0,Range{699,700,-old,old});
 printf("j %d y=1/2 p=1/8 t=1/256 xi=12 b=3/2 alpha=0 rank=0\n",JJ);
 printf("correct upper ");u.second.print(22);printf(" legacy lower ");v.first.print(22);puts("");
 check(u.second<v.first,"separated mass");
 puts("disjoint PASS");
}
