#include "arb_core.hpp"
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <cmath>
#include <iostream>
using namespace grproof;
using namespace std;
Arb trig(int i,int n,bool c=false){
 Arb a,x=Arb(i)/n;
 if(c)arb_cos_pi(a.v,x.v,precision);else arb_sin_pi(a.v,x.v,precision);
 return a;
}
void solve(int W,int H){
 int n=W*H;
 vector<Arb> C(n*n),v(n),L(n*n),d(n);
 Arb gap;
 for(int y=1;y<=H;y++)for(int x=1;x<=W;x++){
    Arb lambda=4-2*trig(x,W+1,true)-2*trig(y,H+1,true);
    Arb variance=sqrt(lambda/(4+lambda));
    if(x+y==2){
       Arb a=1+lambda/2;
       arb_log(gap.v,(a+sqrt(a*a-1)).v,precision);gap=2*gap;
    }
    vector<Arb> u(n);
    for(int i=0;i<n;i++){
       u[i]=sqrt(4*variance/((W+1)*(H+1)))*trig(x*(1+i%W),W+1)*trig(y*(1+i/W),H+1);
    }
    if(x+y==2)v=u;
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++)C[i*n+j]=C[i*n+j]+u[i]*u[j];
 }
 Arb r,s,m;
 for(int i=0;i<n;i++){
    for(int j=0;j<=i;j++){
       Arb a=C[i*n+j];
       for(int l=0;l<j;l++)a=a-L[i*n+l]*L[j*n+l];
       if(i==j){require(a>0,"pivot");L[i*n+j]=sqrt(a);}
       else L[i*n+j]=a/L[j*n+j];
    }
    for(int j=0;j<i;j++)v[i]=v[i]-L[i*n+j]*v[j];
    v[i]=v[i]/L[i*n+i];
    Arb next=r+v[i]*v[i];
    d[i]=sqrt(next*next-r*r);r=next;
    s=s+d[i];arb_max(m.v,m.v,d[i].v,precision);
 }
 require((r-1).contains_zero()&&arb_rel_accuracy_bits(r.v)>120,"projection");
 cout<<"limit "<<W<<" "<<H<<" "<<gap.canonical(30)<<" "<<(m*s).canonical(24);
 for(auto t:d)cout<<" "<<t.canonical(20);
 cout<<endl;
}
int main(int argc,char** argv){
 require(argc==2,"bits");Precision bits(stoi(argv[1]));flint_set_num_threads(1);
 solve(1,1);solve(2,1);solve(2,2);solve(3,2);
 for(int i:{3,4,6,8,12,16})solve(i,i);
 cout<<"gaussian OK"<<endl;
}
