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
U mix(U x){
 x^=x>>29;x*=0xd6e8feb86659fd93ULL;x^=x>>32;x*=0x9e3779b97f4a7c15ULL;return x^(x>>31);
}
// Twelve- and thirteen-step joins. Low three bits store the true last
// incoming direction. Equal compressed pairs overcount, never undercount.
struct Join {
 static constexpr int lg=24;
 static constexpr unsigned mask=(1u<<lg)-1;
 vector<uint32_t> vals,off,pos;
 U total;
 template<int mode> void dfs(int v,int z,int prev,int n,U sig){
   if(n){
      for(int i=0;i<6;i++)if(i!=prev){
         Edge e=A[z][i];dfs<mode>(v+e.dx,e.t,e.rev,n-1,sig^mix(v+e.label));
      }
      return;
   }
   U key=mix(sig^mix(v));unsigned h=key&mask;
   uint32_t t=uint32_t(key>>lg)&~7u;
   if constexpr(mode==0) off.at(h+1)++;
   if constexpr(mode==1) vals.at(pos.at(h)++)=t+prev;
   if constexpr(mode==2){
      uint32_t l=off.at(h),r=off.at(h+1);
      for(;l<r;l++)if((vals[l]&~7u)==t&&int(vals[l]&7)!=prev)total++;
   }
 }
 void count(int h,int n){
    int u=vertex(0);auto e=A[0][h];total=0;
    off.assign(mask+2,0);
    dfs<0>(u+e.dx,e.t,e.rev,n-1,mix(u+e.label));
    for(unsigned i=0;i<=mask;i++)off[i+1]+=off[i];
    pos=off;vals.resize(off.back());
    dfs<1>(u+e.dx,e.t,e.rev,n-1,mix(u+e.label));
    for(unsigned i=0;i<=mask;i++)if(pos[i]!=off[i+1])throw runtime_error("bucket");
    dfs<2>(u,0,h,n,0);
    cout<<"balanced "<<h<<" "<<2*n<<" "<<total<<endl;
 }
};
int main(){
 graph();Join J;J.vals.reserve(244140625);
 for(int n:{11,12,13})for(int h:{0,2})J.count(h,n);
 cout<<"joins OK"<<endl;
}
