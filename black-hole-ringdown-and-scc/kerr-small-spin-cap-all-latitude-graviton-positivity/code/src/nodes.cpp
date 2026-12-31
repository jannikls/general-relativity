#include "base.hpp"
int main(int argc,char**argv){
 init(argc,argv);
 vector<A> values(P*T*B),x(P),y(T),z(B),errP(P);
 for(int j=0;j<P;j++)x[j]=4+4*node(j,P);
 for(int j=0;j<T;j++)y[j]=q(3,2)*node(j,T);
 for(int j=0;j<B;j++)z[j]=4+10*node(j,B);
 atomic<int> done(0);
 parallel(P,[&](int i){
   int R=x[i]<1?10:x[i]<3?11:x[i]<5?13:x[i]<7?14:16;
   for(int j=0;j<T;j++)for(int k=0;k<B;k++){
     A a=valueW(z[k],y[j],x[i],R);
     check(arb_is_finite(a.a),"node");
     errP[i]=hi(errP[i],radius(a));values[(i*T+j)*B+k]=a;
   }
   if((++done)%15==0){printf("complete %d/%d\n",(int)done,P);fflush(stdout);}
 });
 A top=0;for(auto&r:errP)top=hi(top,r);
 printf("count %d worst w radius ",P*T*B);top.print();puts("");
 FILE*f=fopen(("nodes"+to_string(prec)).c_str(),"w");check(f,"output");
 for(auto&r:values){arb_dump_file(f,r.a);fputc('\n',f);}check(!ferror(f)&&!fclose(f),"write");
}
