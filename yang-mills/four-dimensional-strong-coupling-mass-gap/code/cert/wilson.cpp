#include "balls.hpp"
#include <flint/arb_hypgeom.h>
#include <array>
#include <iostream>
#include <map>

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
using Triple=array<int,3>;
void tensors(Arb b){
 Vec raw[7];map<Triple,Vec> T;raw[0][{0,0}]=1;
 for(int j=1;j<=6;j++){
   auto I=bessel(b*j/3,82);
   for(int n=0;n<=20;n++)for(int p=0;p<=n;p++)
      raw[j][{p,n-p}]=detsum(p,n-p,I,b*j/3);
 }
 Arb z=raw[1][{0,0}],g=raw[1][{1,0}]/z;
 require(z>1&&exponential(b)-1<Arb(22)/10,"coefficient scale");
 for(int k=0;k<=6;k++){
   for(auto &[r,t]:raw[1]){
      Arb v;
      for(int j=0;j<=k;j++)v=v+((k-j)%2?-1:1)*choose(k,j)*raw[j][r]/power(z,j);
      T[{0,0,k}][r]=v;
   }
   for(int i=0;i<=k;i++)for(int j=0;j<=k-i;j++){
     int h=k-i-j;if(!i&&!j)continue;
     int a=i?1:-1;
     for(auto &[r,t]:T[{i-(i>0),j-(i==0),h}]){
        auto [p,q]=r;
        auto add=[&](int u,int v){
           if(u>=0&&v>=0&&u+v<=20-k)T[{i,j,h}][{u,v}]=T[{i,j,h}][{u,v}]+t*g;
        };
        add(p+a,q);add(p-a,q+a);add(p,q-a);
     }
   }
   for(int i=0;i<=k;i++)for(int j=0;j<=k-i;j++){
      int h=k-i-j;
      Arb mx[6],rest=power(3*g,i+j)*power(exponential(b)/z-1-6*g,h);
      for(int n=0;n<=14;n++)for(int p=0;p<=n;p++){
         int q=n-p,d=dim(3,p,q);
         Arb v;
         for(int a=0;a<=h;a++)for(int l=0;l<=h-a;l++)
            v=v+((a+l)%2?-1:1)*choose(h,a)*choose(h-a,l)*T[{i+a,j+l,h-a-l}][{p,q}];
         rest=rest-d*v;
         v=v/d;
         int e=n<2?p+2*q:3+(p+2*q)%3;
         arb_max(mx[e].v,mx[e].v,v.v,precision);
      }
      rest=rest/(136*136);
      for(int e=3;e<6;e++)arb_max(mx[e].v,mx[e].v,rest.v,precision);
      cout<<"ring "<<i<<" "<<j<<" "<<h;
      for(auto &m:mx)cout<<" "<<m.canonical(18);
      cout<<"\n";
   }
 }
}
int main(int argc,char** argv){
 require(argc==2,"bits");precision=stoi(argv[1]);flint_set_num_threads(1);
 require(precision==256||precision==512,"precision");
 Arb b2=Arb(8232)/10000,b3=Arb(115)/100;
 planar(2,b2);planar(3,b3);tensors(b3);
 for(int j=1;j<=128;j++){
    Arb x=b2*j/128,y=b3*j/128;
    auto I=bessel(x,2),J=bessel(y/3,64);
    Arb v=I[2]/I[1],a=y*detsum(1,0,J,y/3)/(3*detsum(0,0,J,y/3));
    require(v<Arb(200225)/1000000&&a<Arb(81)/1000,"admission");
    cout<<"bin "<<j<<" "<<x.canonical(10)<<" "<<v.canonical(20)<<" "<<y.canonical(10)<<" "<<a.canonical(20)<<"\n";
 }
 cout<<"Wilson characters OK bits="<<precision<<"\n";
}
