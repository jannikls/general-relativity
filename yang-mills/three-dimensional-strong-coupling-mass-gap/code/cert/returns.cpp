// Degree-four arc graph. Count all 48 types.
#include "arb_core.hpp"
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <cmath>
#include <array>
#include <iostream>
using namespace std;
using namespace grproof;
using U=uint64_t;
constexpr int dirs[8]={0,0,2,3,3,1,2,1};
constexpr int shifts[4]={0,3,5,6};
int step(int i){return 1<<(6*i);}
int par(int x){return (x&1)+((x>>5)&2)+((x>>10)&4);}
int color(int l){
 for(int i=0;i<4;i++)if(dirs[par(l/4)^shifts[i]]==l%4)return i;
 throw runtime_error("colour");
}
int base(int t){int x=0;for(int a=0;a<3;a++)x+=(32+((t>>a)&1))*step(a);return x;}
int vertex(int z){return 4*base(z/3)+z%3;}
int type(int v){return 3*par(v/4)+v%4;}
int face(int y,int i,int j,int c){
 for(int v:{4*y+i,4*y+j,4*(y+step(j))+i,4*(y+step(i))+j})if(color(v)==c)return v;
 throw runtime_error("face");
}
struct Edge{int dx,label,rev,t;};
Edge A[24][4];
bool active(int z){int c=color(vertex(z));return c==1||c==2;}
void graph(){
 for(int z=0;z<24;z++)if(active(z)){
    int u=vertex(z),i=u%4,n=0;
    for(int j=0;j<3;j++)if(i!=j)for(int y:{u/4,u/4-step(j)}){
        int w=face(y,i,j,3-color(u)),l=face(y,i,j,3);
        A[z][n++]={w-u,l-u,-1,type(w)};
    }
 }
 for(int z=0;z<24;z++)if(active(z))for(auto& e:A[z]){
    for(int i=0;i<4;i++)if(A[e.t][i].dx==-e.dx)e.rev=i;
    require(e.rev>=0&&e.label==e.dx+A[e.t][e.rev].label,"reverse");
 }
}
int tile(int u){
 int t=0;for(int i=2;i>=0;i--)t=8*t+((u/4>>(6*i+1))&7);
 return type(u)+24*t;
}
constexpr int N=24*512*4;
vector<int> back(N,-1),valid;
void torus(){
 for(int i=0;i<N;i+=4)if(active(i/4%24)){
    valid.push_back(i);
    int u=vertex(i/4%24);for(int a=0;a<3;a++)u+=8*step(a)*((i/96>>(3*a))&7);
    for(int j=0;j<4;j++){
       Edge e=A[i/4%24][j];back[i+j]=4*tile(u+e.dx)+e.rev;
    }
 }
 for(int i:valid)for(int j=i;j<i+4;j++)require(back.at(back[j])==j,"tile");
}
void ordinary(int z,int h){
 constexpr U D=1000000000000000ULL;
 int start=z*4+h;
 vector<U> f(N),g(N);f[start]=D;
 for(int n=1;n<=80;n++){
    for(int i:valid){
        U s=0;for(int j=0;j<4;j++)s+=f[back[i+j]];
        for(int j=0;j<4;j++)g[i+j]=(s-f[back[i+j]]+2)/3;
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
 static constexpr int bucket=14;
 template<bool put> void dfs(int v,int z,int prev,int n,U sig){
    if(n){
       for(int i=0;i<4;i++)if(i!=prev){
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

#include <unordered_map>
#include <queue>
// Histories are coded from newest to oldest, by the reverse first arc
// and ternary choices (in two-bit fields) after the first.
void memory(){
 constexpr int R=12;

 unordered_map<int,int> D[24];
 for(int z=0;z<24;z++)if(active(z)){
    queue<int> q;q.push(vertex(z));D[z][0]=0;
    while(!q.empty()){
       int u=q.front();q.pop();
       int n=D[z].at(u-vertex(z));
       if(n==R/2)continue;
       for(auto e:A[type(u)])if(D[z].emplace(u+e.dx-vertex(z),n+1).second)q.push(u+e.dx);
    }
 }
 vector<U> words;unordered_map<U,int> ids;
 auto add=[&](U x){
    auto r=ids.emplace(x,int(words.size()));if(r.second)words.push_back(x);return r.first->second;
 };
 for(int z=0;z<24;z++)if(active(z))for(int j=0;j<4;j++)add(4*z+j+128);
 vector<array<int,3>> rows;
 for(size_t t=0;t<words.size();t++){
    U v=words[t];int z=(v&127)/4,h=v%4;
    array<int,3> row{};
    for(int j=0;j<4;j++)if(j!=h){
       Edge e=A[z][j];int p=-e.dx,a=z,b=h,l=1,r=0;
       U w=4*e.t+e.rev,m=v>>7;
       while(true){
          Edge g=A[a][b];p+=g.dx;
          auto i=D[e.t].find(p);if(i==D[e.t].end()||l+1+i->second>R)break;
          if(!p)r++;
          if(l==R-1)break;
          w|=U(l==1?h-(h>j):m%4)<<(7+2*(l-1));l++;
          if(l>2)m>>=2;
          if(m==1)break;
          a=g.t;b=m%4;b+=b>=g.rev;
       }
       require(r<=3&&words.size()<8000000,"memory limit");
       row.at(j-(j>h))=4*add(w|(U(1)<<(7+2*(l-1))))+r;
    }
    rows.push_back(row);
 }
 cout<<"memory "<<R<<" "<<words.size()<<endl;
 constexpr U B=1000000000000ULL;
 constexpr U weight[]={3000,2180,1635,1308};
 vector<U> f(rows.size(),B),g(rows.size());
 for(int k=1;k<=50;k++){
    U q=0;
    for(size_t j=0;j<f.size();j++){
       U s=0;for(int a:rows[j])s+=weight[a%4]*f[a/4];
       g[j]=(s+8999)/9000;
       require(g[j]&&g[j]<=f[j],"monotone");
       if(k==50)q=max(q,U((__uint128_t(g[j])*100000000+f[j]-1)/f[j]));
    }
    if(k==50)cout<<"perron "<<q<<" "<<*min_element(f.begin(),f.end())<<" "<<*max_element(f.begin(),f.end())<<endl;
    cout<<"bound "<<k<<" "<<*max_element(g.begin(),g.end())<<endl;
    f.swap(g);
 }
}

int main(int argc,char**argv){
 require(argc==2,"bits");Precision bits(stoi(argv[1]));flint_set_num_threads(1);
 graph();torus();memory();Join j;
 for(int z=0;z<24;z++)if(active(z))for(int h=0;h<4;h++){
   ordinary(z,h);
   for(int m=2;m<=13;m++)j.count(z,h,m);
 }
 cout<<"returns OK\n";
}
