#include "ray.hpp"
void job(Row r,ostream &out){
 int a=r[2],b=r[3],R=14;
 int last[]={14,18,22,25,28,31,34,37};
 Kerr k(hull(B(r[0])/1000000,B(r[1])/1000000));
 B neg,smallm,wide;
 for(int l=a;l<b;l++){
  for(int m=-1;m>=-l;m--){
   if(-m*k.u/k.h>14)break;
   neg=neg+adaptive(k,l,m,0,14,1,8);
  }
  if(l>last[0])wide=wide+adaptive(k,l,0,0,14,1,8);
  for(int m=1;m<=max(7,l/R);m++){
   if(m<8&&l<=last[m])continue;
   for(int side:{-1,1})smallm=smallm+adaptive(k,l,m,0,14,side,8);
  }
 }
 out<<upper(neg).str(10)<<" "<<upper(wide).str(10)<<" "<<upper(smallm).str(10);
}
int main(int,char**v){return parallel(v,v[3],job);}
