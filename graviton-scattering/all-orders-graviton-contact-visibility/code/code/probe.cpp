// Single thread. Integer unipotent shift, Bose orbit sums and forward differences.
#ifdef NDEBUG
#error "Verification requires active assertions"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
#ifndef MODULUS
#define MODULUS 1000003
#endif
constexpr int p=MODULUS;
using V=vector<int>;
using S=array<long long,2>;
using Table=array<int,128>;
int m,h,d,n;
mt19937 gen;
int pick(int r){return int(gen()%r);}
int mod(long long x){x%=p;return x<0?x+p:x;}
int mul(int x,int y){return (long long)x*y%p;}
int inv(int x){int a=1;for(int e=p-2;e;e/=2,x=mul(x,x))if(e&1)a=mul(a,x);return a;}
long long det(S x,S y){return x[0]*y[1]-x[1]*y[0];}
void add(S& a,long long z,S b){for(int i=0;i<2;i++)a[i]+=z*b[i];}
S vec(){return {pick(61)-30,pick(61)-30};}
int cut(){return h==m?4:8;}
vector<Table> rows(){
    int j=h==m?1:h;
    vector<S> l(m),r(m);
    for(auto& x:l)x=vec();
    for(auto& x:r)x=vec();
    l[0]={1,0};l[j]={0,1};r[0]=r[j]={0,0};
    for(int i=1;i<m;i++)if(i!=j){add(r[0],-l[i][0],r[i]);add(r[j],-l[i][1],r[i]);}
    vector<Table> v;
    for(int z=0;z<=cut();z++){
        Table b{};
        for(int i=0;i<m;i++)for(int k=0;k<m;k++){
            b[8*i+k]=mod(det(l[i],l[k]));b[64+8*i+k]=mod(det(r[i],r[k]));
        }
        v.push_back(b);add(l[0],1,l[j]);add(r[j],-1,r[0]);
    }
    return v;
}
// Independent pairing algorithm: at saturation attach every outstanding stub to the hub.
bool edges(V a,V& w,int offset){
    int u=accumulate(a.begin(),a.end(),0);
    while(u){
        int i=max_element(a.begin(),a.end())-a.begin();
        if(2*a[i]>u)return false;
        int j;
        if(2*a[i]==u){for(j=0;j<m;j++)if(i!=j&&a[j])break;}
        else{
            if(pick(2))do{i=pick(m);}while(!a[i]);
            do{j=pick(m);}while(!a[j]||i==j);
        }
        int q=pick(3)?1:min(a[i],a[j]);
        for(int z=0;z<q;z++)w.push_back(offset+8*min(i,j)+max(i,j));
        u-=2*q;a[i]-=q;a[j]-=q;
    }
    return true;
}
V graph(){
    for(;;){
        V a(m),b,g;
        for(int i=0;i<d;i++)a[pick(m)]++;
        b=a;
        for(int i=0;i<m;i++)(i<h?a:b)[i]+=4;
        if(edges(a,g,0)&&edges(b,g,64))return g;
    }
}
vector<unsigned char> orbit(const V& g){
    V q(m);iota(q.begin(),q.end(),0);
    vector<unsigned char> u;
    do{
        do{for(int e:g)u.push_back((e&64)+8*q[(e>>3)&7]+q[e&7]);}while(next_permutation(q.begin()+h,q.end()));
    }while(next_permutation(q.begin(),q.begin()+h));
    return u;
}
int main(int argc,char**argv){
    for(int a=2;a*a<=p;a++)assert(p%a);
    int seed=argc>1?atoi(argv[1]):100;
    while(cin>>m>>h>>d>>n){
        if(!n)continue;
        gen.seed(seed+10000*m+100*h+d);
        vector<vector<Table>> a;
        for(int k=0;k<n+2;k++)a.push_back(rows());
        vector<V> basis(n+2);
        int rank=0,tries=0;
        cout<<"class "<<m<<" "<<h<<" "<<d<<" "<<n<<" "<<p<<" "<<seed<<endl;
        while(rank<n&&tries++<4000){
            auto g=graph();auto u=orbit(g);
            V col;
            for(auto& v:a){
                long long diff=0;int c=1,z=0;
                for(auto& b:v){
                    long long sum=0;
                    for(size_t t=0;t<u.size();){
                        int val=b[u[t++]];
                        for(size_t j=1;j<g.size();j++)val=mul(val,b[u[t++]]);
                        sum+=val;
                    }
                    diff+=c*sum;c=-c*(cut()-z)/(z+1);z++;
                }
                col.push_back(mod(diff));
            }
            for(int i=0;i<n+2;i++)if(col[i]){
                if(basis[i].empty()){
                    int q=inv(col[i]);
                    cout<<"pivot "<<i<<" "<<col[i]<<" :";
                    for(int e:g)cout<<" "<<e;
                    cout<<endl;
                    for(auto& x:col)x=mul(q,x);
                    basis[i]=col;rank++;break;
                }
                int t=col[i];
                for(int j=i;j<n+2;j++)col[j]=mod(col[j]-mul(t,basis[i][j]));
            }
        }
        cout<<"rank "<<rank<<" attempts "<<tries<<endl;
        assert(rank==n);
    }
}
