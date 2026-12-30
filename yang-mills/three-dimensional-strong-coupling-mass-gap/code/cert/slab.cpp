#include "arb_core.hpp"
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <cmath>
#include <flint/arb_hypgeom.h>
#include <map>
#include <iostream>
using namespace std;
using namespace grproof;
using M=ArbMat;
using V=map<array<int,3>,Arb>;
Arb expA(Arb a){Arb b;arb_exp(b.v,a.v,precision);return b;}
Arb trace(const M&A){Arb v;for(int i=0;i<A.rows();i++)v=v+A(i,i);return v;}
M mul(const M&A,const M&B){
 M C(A.rows(),B.cols());arb_mat_mul(C.v,A.v,B.v,precision);return C;
}
M scale(const M&A,Arb x){
 M C(A.rows(),A.cols());arb_mat_scalar_mul_arb(C.v,A.v,x.v,precision);return C;
}
M sub(const M&A,const M&B){
 M C(A.rows(),A.cols());arb_mat_sub(C.v,A.v,B.v,precision);return C;
}
M tr(const M&A){M B(A.cols(),A.rows());arb_mat_transpose(B.v,A.v);return B;}
Arb dot(const M&A,const M&B){return mul(tr(A),B)(0,0);}
M powM(M A,int n){
 M B(A.rows(),A.rows());arb_mat_one(B.v);
 for(int j=0;j<n;j++)B=mul(B,A);
 return B;
}
// Nonzero eigenvalues are nonnegative, including for the product GH.
Arb top(M A){
 for(int i=0;i<8;i++)A=mul(A,A);
 Arb a=trace(A),b=trace(mul(A,A));
 require(a>0&&b>0,"power sums");
 Arb z=hull(b/a,sqrt(b));
 for(int i=0;i<8;i++)z=sqrt(z);
 return z;
}
int C(int p){return p*(p+2);}
V shift(const V& a,bool swapPQ){
 V out;
 for(auto&kv:a){
    auto [p,q,s]=kv.first;const Arb& v=kv.second;
    if(swapPQ)swap(p,q);
    for(int y:{s-1,s+1})if(y>=0){
        Arb d=s?Arb(C(s)+C(p)-C(q))*(C(y)-C(s)-3)/(2*C(s)):Arb(0);
        Arb plus=(d/2+p+2)/(2*p+2);
        for(int x:{p-1,p+1}){
            Arb P=x>p?plus:1-plus;
            if(x<0||abs(x-q)>y||y>x+q){require(P.contains_zero(),"triangle");continue;}
            Arb w=sqrt(Arb((p+1)*(y+1))/((s+1)*(x+1)))*P;
            auto k=array<int,3>{x,q,y};if(swapPQ)swap(k[0],k[1]);
            out[k]=out[k]+w*v;
        }
    }
 }
 return out;
}
vector<Arb> halfcoeff(int L,Arb b,Arb Z){
 // integral on x<0 of U_j(x) e^(b*x) against semicircle
 vector<Arb> a={Arb(1)/2,-2/(3*pi())},out;
 for(int i=2;i<=170+L;i++)a.push_back(a[i-2]*(i-1)/(i+2));
 Arb term=1;for(int i=1;i<=171;i++)term=term*b/i;
 vector<Arb> prev,cur={1};
 for(int j=0;j<=L;j++){
    Arb z;
    for(int i=170;i>=0;i--){
        Arb s;for(int l=0;l<=j;l++)s=s+cur[l]*a[i+l];
        z=s+z*b/(i+1);
    }
    out.push_back(inflate(z,term*(j+1)/(1-b/172))/Z);
    vector<Arb> next(j+2);
    for(int l=0;l<=j;l++)next[l+1]=2*cur[l];
    for(int l=0;l<j;l++)next[l]=next[l]-prev[l];
    prev.swap(cur);cur.swap(next);
 }
 return out;
}
V apply(const V& start,bool second,const vector<Arb>& coef,int cut){
 V result,prev,cur=start;
 for(int i=0;i<=2*cut;i++){
    for(auto& [r,v]:cur)if(r.at(second)<=cut)result[r]=result[r]+v*coef.at(i);
    if(i==2*cut)break;
    V next=shift(cur,second);
    for(auto& [r,v]:prev)next[r]=next[r]-v;
    for(auto it=next.begin();it!=next.end();){
        if(it->first.at(second)>3*cut-i-1)it=next.erase(it);
        else it++;
    }
    prev.swap(cur);cur.swap(next);
 }
 return result;
}
void solve(int width,int twice){
 Arb b=Arb(twice)/2;
 int k=(twice+1)/2;
 vector<Arb> u,coef;Arb Z;
 for(int i=0;i<=30;i++){
    Arb a,nu(i+1);arb_hypgeom_bessel_i(a.v,nu.v,b.v,precision);
    if(!i)Z=2*a/b;
    u.push_back(2*a/(b*Z));coef.push_back((i+1)*u.back());
    if(i)require(u[i-1]>u[i]&&u[i]>0,"decreasing");
 }
 Arb tol=1/power(Arb(10),15);
 require(power(u[15],3)<tol,"large spins");
 vector<array<int,3>> spin;vector<Arb> weight;int cut=0;
 for(int p=0;p<15;p++)for(int q=0;q<(width==1?1:15);q++){
    for(int l=abs(p-q);l<=p+q;l+=2){
        Arb w=power(u[p]*u[q],3)*u[l];
        if(w<tol)continue;
        spin.push_back({p,q,l});weight.push_back(sqrt(w));cut=max({cut,p,q});
    }
 }
 auto neg=halfcoeff(2*cut,b,Z);
 int n=spin.size();M B(n,n),H(n,n);
 for(int j=0;j<n;j++){
    V src={{spin[j],1}};
    if(width==2)src=apply(src,true,coef,cut);
    V a=apply(src,false,coef,cut),h=apply(src,false,neg,cut);
    for(int i=0;i<n;i++){
        B.set(i,j,a[spin[i]]*weight[i]*weight[j]);
        H.set(i,j,h[spin[i]]*weight[i]*weight[j]);
        if(i<j)require(arb_overlaps(B(i,j).v,B(j,i).v)&&arb_overlaps(H(i,j).v,H(j,i).v),"selfadjoint");
    }
 }
 require((B(0,0)-1).contains_zero(),"Haar norm");
 M v(n,1);v.set(0,0,1);
 for(int i=0;i<42;i++){
    v=mul(B,v);Arb pivot=mid(v(0,0));
    for(int j=0;j<n;j++)v.set(j,0,mid(v(j,0)/pivot));
 }
 M x=mul(B,v);
 v=scale(v,1/sqrt(dot(v,x)));
 x=mul(B,v);
 Arb lam=dot(x,x); // Rayleigh quotient on Fv
 M r=sub(x,scale(v,lam));
 Arb eta=power(expA(b)/Z,width)*tol;
 Arb res=sqrt(upper(abs(dot(r,mul(B,r)))))+eta;
 Arb second=trace(B)-lam+eta;
 require(lam-second>2*res,"isolation");
 Arb dv=2*res/(lam-second); // vacuum vector distance
 M y=mul(H,v);Arb p=dot(v,y);
 require(p>0&&1>2*p,"binary event");
 Arb proj=4*dv/sqrt(p)+2*dv;
 M z=scale(sub(y,scale(x,p)),1/sqrt(p*(1-p)));
 M A=scale(sub(B,mul(x,tr(x))),1/lam);
 M D=sub(A,scale(mul(z,tr(z)),1/lam));
 M J=powM(A,k-1);
 Arb a=dot(z,mul(J,z))/lam;
 Arb c=sqrt(dot(z,mul(powM(A,2*k-1),z))/lam-a*a);
 Arb d=top(mul(D,J));
 Arb ratio=top(A);
 Arb diff=(eta+res)/lam+4*dv;
 Arb err=k*diff*power(1+diff,k-1)+2*proj;
 ratio=inflate(ratio,diff);
 Arb gamma=power(ratio,2*k);
 a=inflate(a,err);c=inflate(c,err);d=inflate(d,err);
 require(a>0&&c>0&&d>0&&gamma>0&&gamma<1&&a+c<1&&c+d<1,"Schur");
 cout<<"grid "<<width<<" "<<twice<<" "<<k<<" "<<n<<" "<<cut;
 for(auto &t:vector<Arb>{lam,eta,res,p,ratio,gamma,a,c,d,err})
    cout<<" "<<t.canonical(20);
 cout<<endl;
}
int main(int argc,char** argv){
 require(argc==2,"bits");Precision bits(stoi(argv[1]));flint_set_num_threads(1);
 for(int w:{1,2})for(int b:{2,3,4,6,8})solve(w,b);
 cout<<"slab OK"<<endl;
}
