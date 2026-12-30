#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using U=uint64_t;
#define check(b) if(!(b))throw runtime_error(#b);
constexpr int dirs[16]={0,0,2,3,3,1,2,1,1,2,1,3,3,2,0,0};
constexpr int shift[4]={0,3,5,6};
constexpr int O=32*266305;
int bit(int x,int a){return (x>>(6*a))&1;}
int par(int x){return bit(x,0)+2*bit(x,1)+4*bit(x,2)+8*bit(x,3);}
int step(int i){return 1<<(6*i);}
int color(int l){
 for(int i=0;i<4;i++)if(dirs[par(l/4)^shift[i]]==l%4)return i;
 throw runtime_error("colour");
}
int base(int t){int x=O;for(int a=0;a<4;a++)if(t>>a&1)x+=step(a);return x;}
int vertex(int z){return 4*base(z%16)+dirs[(z%16)^shift[z/16+1]];}
int type(int v){return 16*(color(v)-1)+par(v/4);}
int face(int y,int i,int j,int c){
 for(int v:{4*y+i,4*y+j,4*(y+step(j))+i,4*(y+step(i))+j})if(color(v)==c)return v;
 throw runtime_error("face");
}
struct Edge{int dx,label,rev,t;};
Edge A[32][6];
void graph(){
 for(int z=0;z<32;z++){
    int u=vertex(z),i=u%4,n=0;
    for(int j=0;j<4;j++)if(i!=j)for(int y:{u/4,u/4-step(j)}){
        int w=face(y,i,j,3-color(u)),l=face(y,i,j,3);
        A[z][n++]={w-u,l-u,-1,type(w)};
    }
 }
 for(auto& row:A)for(auto& e:row){
    for(int i=0;i<6;i++)if(A[e.t][i].dx==-e.dx)e.rev=i;
    check(e.rev>=0&&e.label==e.dx+A[e.t][e.rev].label);
 }
}
constexpr U B=1000000000000ULL;
// The state is a directed arc and six base-five continuations (seven edges).
// Append a step, checking its head against all eight previous positions.
void memory(){
 constexpr int K=15625,N=32*6*K;
 vector<array<int,5>> next(N);
 for(int i=0;i<N;i++){
    int z=i/K/6,h=i/K%6,u=0,v[8]={};
    int j2=-1,last=-1,idx=i%K;
    for(int a=0,d=K;a<7;a++,d/=5){
        if(a){h=idx/d%5;h+=h>=last;}
        Edge e=A[z][h];u+=e.dx;v[a+1]=u;
        if(a==1)j2=z*6+h;
        z=e.t;last=e.rev;
    }
    for(int b=0;b<5;b++){
        int w=u+A[z][b+(b>=last)].dx;
        bool repeat=(w==v[0]||w==v[2]||w==v[4]);
        int dest=j2*K+(idx*5+b)%K;
        next[i][b]=repeat?~dest:dest;
    }
 }
 vector<U> f(N,B),g(N);
 for(int n=1;n<=24;n++){
    U hi=0,lo=B;
    for(int i=0;i<N;i++){
       U s=0;for(int a:next[i])s+=a<0?69*f[~a]:100*f[a];
       g[i]=(s+499)/500;
       hi=max(hi,g[i]);lo=min(lo,g[i]);
    }
    if(n==24){
       U q=0;
       for(int i=0;i<N;i++) q=max<U>(q,(1000000*g[i]+f[i]-1)/f[i]);
       cout<<"ratio "<<q<<endl;
    }
    f.swap(g);
    if(!(n%4))cout<<"memory "<<n<<" "<<lo<<" "<<hi<<"\n";
 }
}
// Return probability comparison on (Z/16)^4. All entries rounded up.
int tile(int u){
 int t=0;for(int i=3;i>=0;i--)t=8*t+((u/4>>(6*i+1))&7);
 return type(u)+32*t;
}
void ordinary(int z,int h){
 constexpr int N=32*4096*6;
 vector<int> back(N);
 for(int i=0;i<N;i+=6){
    int u=vertex(i/6%32);for(int a=0;a<4;a++)u+=8*step(a)*((i/192>>(3*a))&7);
    for(int j=0;j<6;j++){
       Edge e=A[i/6%32][j];back[i+j]=6*tile(u+e.dx)+e.rev;
    }
 }
 for(int i=0;i<N;i++)check(back[back[i]]==i);
 constexpr U D=1000000000000000ULL;
 int start=z*6+h;
 vector<U> f(N),g(N);f[start]=D;
 for(int n=1;n<=132;n++){
    for(int i=0;i<N;i+=6){
        U s=0;for(int j=0;j<6;j++)s+=f[back[i+j]];
        for(int j=0;j<6;j++)g[i+j]=(s-f[back[i+j]]+4)/5;
    }
    f.swap(g);
    if(!(n%2))cout<<"torus "<<z<<" "<<h<<" "<<n<<" "<<f[start]<<" "<<*max_element(f.begin(),f.end())<<"\n";
 }
}
// XOR maps are used only for upper bounds. Equality of real keys implies
// equality of the compressed keys. The last incoming direction is kept exact.
U mix(U x){
 x^=x>>29;x*=0xd6e8feb86659fd93ULL;x^=x>>32;x*=0x9e3779b97f4a7c15ULL;return x^(x>>31);
}
struct Join{
 vector<U> data;
 vector<int> offsets;
 U total=0;
 static constexpr int bucket=20;
 template<bool put> void dfs(int v,int z,int prev,int n,U sig){
    if(n){
       for(int i=0;i<6;i++)if(i!=prev){
          Edge e=A[z][i];dfs<put>(v+e.dx,e.t,e.rev,n-1,sig^mix(v+e.label));
       }
       return;
    }
    U key=mix(sig^mix(v))&~U(7);
    if(put)data.push_back(key+prev);
    else{
       int i=key>>(64-bucket);
       auto a=lower_bound(data.begin()+offsets[i],data.begin()+offsets[i+1],key);
       while(a!=data.end()&&*a<=key+7){if(int(*a%8)!=prev)total++;a++;}
    }
 }
 void count(int z,int h,int m){
    int u=vertex(z);Edge e=A[z][h];
    data.clear();total=0;
    dfs<true>(u+e.dx,e.t,e.rev,m-1,mix(u+e.label));
    sort(data.begin(),data.end());
    offsets.assign((1<<bucket)+1,0);
    for(U k:data)offsets[(k>>(64-bucket))+1]++;
    for(int i=0;i<(1<<bucket);i++)offsets[i+1]+=offsets[i];
    dfs<false>(u,z,h,m,0);
    cout<<"balanced "<<z<<" "<<h<<" "<<2*m<<" "<<total<<endl;
 }
};
int main(){
 graph();memory();
 Join J;J.data.reserve(9765625);
 for(int h:{0,2}){
    int u=vertex(0);
    cout<<"root 0 "<<h<<" "<<u<<" "<<u+A[0][h].dx<<endl;
    ordinary(0,h);
    for(int m=2;m<=11;m++)J.count(0,h,m);
 }
 cout<<"strand checks OK\n";
}
