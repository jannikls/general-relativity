#include "arb_core.hpp"
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <cmath>
#include <flint/arb_hypgeom.h>
#include <array>
#include <iostream>
#include <map>
using namespace grproof;
using namespace std;
using Rep=pair<int,int>;
using Vec=map<Rep,Arb>;
Arb logarithm(Arb x){Arb y;arb_log(y.v,x.v,precision);return y;}
Arb exponential(Arb x){Arb y;arb_exp(y.v,x.v,precision);return y;}
Arb error(Arb x,Arb t){arb_add_error(x.v,t.v);return x;}
int dim(int N,int p,int q){return N==2?p+1:(p+1)*(q+1)*(p+q+2)/2;}
// Tensor powers of the normalized real trace. The integer multiplicities
// are scaled by the degree factor at each step.
Vec series(int N,Arb b,int limit,Arb& rem){
 Vec S,V;V[{0,0}]=1;
 Arb bound=1;
 for(int k=0;k<=limit;k++){
   Vec W;Arb t=b/((N==2?2:6)*(k+1));
   for(auto& [key,v]:V){
     auto [p,q]=key;S[key]=S[key]+v;
     auto add=[&](int i,int j){if(i>=0&&j>=0)W[{i,j}]=W[{i,j}]+v*t;};
     add(p+1,q);add(p-1,q);
     if(N==3){add(p-1,q+1);add(p+1,q-1);add(p,q-1);add(p,q+1);}
   }
   bound=bound*b/(k+1);
   V.swap(W);
 }
 rem=bound/(1-b/(limit+2));
 return S;
}
vector<Arb> bessel(Arb x,int maxn){
 vector<Arb> I;
 for(int j=0;j<=maxn;j++){
    Arb z,nu(j);
    arb_hypgeom_bessel_i(z.v,nu.v,x.v,precision);
    require(z>0,"Bessel");
    I.push_back(z);
 }
 return I;
}
Arb detsum(int p,int q,const vector<Arb>& I,Arb x){
 Arb s;
 constexpr int L=54;
 int lam[3]={p+q,q,0};
 for(int l=-L;l<=L;l++){
   Arb a[3][3];
   for(int i=0;i<3;i++)for(int j=0;j<3;j++)
     a[i][j]=I.at(abs(l+lam[i]-i+j));
   for(int j=0;j<3;j++){
     int k=(j+1)%3,h=(j+2)%3;
     s=s+a[0][j]*(a[1][k]*a[2][h]-a[1][h]*a[2][k]);
   }
 }
 int r=L+1-p-q-2;Arb z=1;
 for(int i=1;i<=r;i++)z=z*x/(2*i);
 return error(s,12*exponential(3*x*x/4)*power(z,3)/(1-power(x/(2*(r+1)),3)));
}
void planar(int N,Arb b){
 Arb tail;auto M=series(N,b,85,tail);
 Arb x=b/N;auto I=bessel(x,72);
 Arb Z=N==2?Arb(0):detsum(0,0,I,x);
 if(N==2){I=bessel(b,72);Z=2*I[1]/b;}
 require(arb_overlaps(Z.v,error(M[{0,0}],tail).v),"partition");
 for(int n=0;n<=12;n++)for(int p=0;p<=n;p++){
   int q=n-p;if(N==2&&q)continue;
   int d=dim(N,p,q);
   Arb c=N==2?d*I[p+1]/I[1]:detsum(p,q,I,x)/Z;
   Arb alt=error(M[{p,q}],tail/d)/error(M[{0,0}],tail);
   require(c>0&&arb_overlaps(c.v,alt.v),"independent characters");
   Arb a=c/d;
   cout<<"rep "<<N<<" "<<p<<" "<<q<<" "<<d<<" "<<c.canonical(50)<<" "<<a.canonical(50)<<"\n";
   if(p==1&&q==0){
      Arb sigma=-logarithm(a),test=-logarithm(alt/d);
      require(arb_overlaps(sigma.v,test.v)&&sigma.canonical(45)==test.canonical(45),"2D digits");
      cout<<"2D "<<N<<" "<<b.canonical(4)<<" "<<sigma.canonical(45)<<"\n";
   }
 }
}
int choose(int n,int k){
 int v=1;
 for(int i=1;i<=k;i++)v=v*(n+1-i)/i;
 return v;
}
// T[k][j] = F^(k-j) times the fundamental part to the power j.
void tensors(int milli){
 Arb b=Arb(milli)/1000;
 Vec raw[5],T[5][5][5];
 raw[0][{0,0}]=1;
 for(int k=1;k<=4;k++){
   auto I=bessel(b*k/3,80);
   for(int n=0;n<=18;n++)for(int p=0;p<=n;p++)
      raw[k][{p,n-p}]=detsum(p,n-p,I,b*k/3);
 }
 Arb z=raw[1][{0,0}],fund=raw[1][{1,0}]/z;
 require(z>1&&exponential(b)-1<9&&b*fund/3<1,"coefficient scale");
 for(int k=0;k<=4;k++){
    for(auto &[r,t]:raw[1]){
       Arb v;
       for(int j=0;j<=k;j++)v=v+((k-j)%2?-1:1)*choose(k,j)*raw[j][r]/power(z,j);
       T[0][0][k][r]=v;
    }
    for(int h=0;h<=k;h++)for(int i=0;i<=k-h;i++){
       int j=k-h-i;
       if(i+j){
         int s=i?1:-1;
         auto &S=T[i-(i>0)][j-(i==0)][h];
         auto &A=T[i][j][h];
         for(auto &[r,t]:S){
            auto [p,q]=r;
            auto add=[&](int a,int d){if(a>=0&&d>=0)A[{a,d}]=A[{a,d}]+t*fund;};
            add(p+s,q);add(p-s,q+s);add(p,q-s);
         }
       }
    }
    for(int h=0;h<=k;h++)for(int i=0;i<=k-h;i++){
       int j=k-h-i;
       Arb mx[9],rest=power(3*fund,i+j)*power(exponential(b)/z-1-6*fund,h);
       for(int n=0;n<=14;n++)for(int p=0;p<=n;p++){
          int q=n-p,d=dim(3,p,q);Arb v;
          for(int l=0;l<=h;l++)for(int m=0;m<=h-l;m++)
            v=v+((l+m)%2?-1:1)*choose(h,l)*choose(h-l,m)*T[i+l][j+m][h-l-m][{p,q}];
          rest=rest-d*v;v=v/d;
          int e=n<2?p+2*q:(n==2?3:6)+(p+2*q)%3;
          arb_max(mx[e].v,mx[e].v,v.v,precision);
       }
       rest=rest/(136*136);
       require(rest<Arb(1)/100000,"high remainder");
       cout<<"tensor "<<milli<<" "<<i<<" "<<j<<" "<<h;
       for(int e=0;e<9;e++){
          Arb v=mx[e];
          if(e>=6)arb_max(v.v,v.v,rest.v,precision);
          // Add half a unit before taking the directed upper endpoint.
          cout<<" "<<(v+Arb(1)/200000000000000L).canonical(14);
       }
       cout<<"\n";
    }
 }
}
void scalar(const char* label,Arb v){
 require(v>0&&arb_rel_accuracy_bits(v.v)>180,"precision");
 cout<<"value "<<label<<" "<<v.canonical(50)<<"\n";
}
void comparisons(){
 Arb k=sqrt(3/(8*pi())),m=1/pi();
 scalar("kinetic",m);scalar("KKN2",k);scalar("KKN3",sqrt(1/pi()));
 require(arb_overlaps(m.v,(2/(2*pi())).v),"Casimir");
 scalar("KKN_rel_Teper",k/(Arb(3353)/10000)-1);
 scalar("Teper_minus_lattice_bound_075",Arb(3353)/10000-Arb(3)/16*sqrt(logarithm(8*(1+sqrt(Arb(13)/4))/3+Arb(1)/8)));
}
void scale(int N,int B,int R){
 Arb end=Arb(B)/1000,r=Arb(R)/10000;
 auto Z=[&](Arb x){
    if(N==2)return 2*bessel(x,1)[1]/x;
    return detsum(0,0,bessel(x/3,60),x/3);
 };
 Arb z=Z(end);
 cout<<"interval "<<N<<" "<<B<<" "<<R<<" "<<z.canonical(45)<<" "<<logarithm(r).canonical(45)<<"\n";
 for(int i:{250,500,750,1000,1250,B}){
    Arb b=Arb(i)/1000;
    Arb radius=i==B?r:r*end*Z(b)/(b*z);
    require(radius>1,"interpolation");
    Arb L=logarithm(radius);
    Arb upper=logarithm(N==2?2*(1+sqrt(1+3*b))/b+b/6:18*(1+b)/b);
    require(upper>L,"cylinder comparison");
    cout<<"ceiling "<<N<<" "<<i<<" "<<upper.canonical(45)<<" "<<(b*sqrt(upper)/(2*N)).canonical(45)<<"\n";
    cout<<"floor "<<N<<" "<<i<<" "<<L.canonical(45)<<" "<<(b*sqrt(L)/(2*N)).canonical(45)<<"\n";
 }
}
int main(int argc,char** argv){
 require(argc==2,"bits");Precision bits(stoi(argv[1]));flint_set_num_threads(1);
 require(precision==256||precision==512,"precision");
 Arb b=Arb(1362)/1000,u=Arb(3169)/10000,p=Arb(3619)/100000,a=Arb(451)/100000,h=Arb(2911)/100000;
 auto I=bessel(b,2);
 require(I[2]/I[1]<u&&b*u<1&&b/4<u*109/100,"SU2 coefficient");
 require(Arb(1302)/100000*exponential(p)/3<a,"soft visits");
 require(Arb(3105)/100000<h*exponential(h+p),"attachment");
 require(u*Arb(10002)/10000*exponential((p+h)/2+a)<Arb(329)/1000,"two closure");
 require(Arb(10005)/10000*exponential(Arb(524)/10000)<Arb(1055)/1000,"three closure");
 require(exponential(Arb(78)/1000)-1+Arb(12)/1000<Arb(95)/1000,"square");
 require(Arb(40)>0 && arb_is_exact(Arb(40).v),"denominator");
 planar(2,b);planar(3,2);tensors(2000);
 scale(2,1362,10002);scale(3,2000,10005);comparisons();
 cout<<"bridge OK\n";
}
