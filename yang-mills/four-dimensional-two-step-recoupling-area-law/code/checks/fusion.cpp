// Separate SU(2) count. Start from the eight-site simple cube, then split each bond.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using List=array<int,24>;
using Code=__uint128_t;
int l[24],r[24],total[12],evenodd[12];
List spins{};
using Row=array<int,7>;
map<Row,long> tally;
struct Net { List s; long mult,cap,dim,wt; };
vector<Net> nets[11][8];
long invariant(int v){
 // Little Weyl integral, weight 0 minus weight 2.
 long P[25]={};P[12]=1;
 for(int i=0;i<24;i++)if(spins[i]&&(v==l[i]||v==r[i])){
  long T[25]={};
  for(int j=0;j<25;j++)if(P[j])for(int k=-spins[i];k<=spins[i];k+=2)T[j+k]+=P[j];
  copy(T,T+25,P);
 }
 return P[12]-P[14];
}
long forest(List s,Code seen=~Code(0)){
 // Partition by reachability with descending dimensions
 int reach[8];for(int i=0;i<8;i++)reach[i]=1<<i;
 long z=1;
 for(int j=5;j>=1;j--)for(int e=0;e<24;e++)if(s[e]==j&&((seen>>(3*e))&7)){
  int a=reach[l[e]],b=reach[r[e]];
  if(a==b)z*=(1+j)*(1+j);
  else for(int &q:reach)if(q&(a|b))q=a|b;
 }
 return z;
}
long chains(int m){
 // Connected paths through bivalent sites. A closed component counts once.
 int degree[8]={};
 unsigned rem=0;
 for(int i=0;i<24;i++)if(spins[i]){
  degree[l[i]]++;degree[r[i]]++; rem|=1u<<i;
 }
 long z=m;
 while(rem){
  int i=countr_zero(rem);rem^=1u<<i;
  int length=1;
  for(int v:{l[i],r[i]})while(degree[v]==2){
   unsigned t=rem;
   while(t){
    int e=countr_zero(t);t&=t-1;
    if(v==l[e]||v==r[e]){
     v^=l[e]^r[e];length++;rem^=1u<<e;break;
    }
   }
   if(!t && !rem)break;
   bool any=false;
   for(int k=0;k<24;k++)if((rem>>k&1)&&(v==l[k]||v==r[k]))any=true;
   if(!any)break;
  }
  z*=spins[i]+1;if(length%2==0)z*=spins[i]+1;
 }
 return z;
}
void split(int i,int E,int flux){
 if(i<12){
  for(int x=0;x<=total[i];x++){
   spins[2*i]=total[i]-x;spins[2*i+1]=x;
   split(i+1,E,flux^((x&1)<<(i/4)));
  }
  return;
 }
 long m=1;
 for(int v=0;v<8;v++)if(!(m*=invariant(v)))return;
 Row key{popcount(unsigned(flux)),E};long dim=1;
 for(int x:spins)if(x){assert(x<=5);key[x+1]++;dim*=x+1;}
 tally[key]+=m;
 if(E>6&&(flux||E>6)&&!((E==8&&(flux==0||flux==1||flux==3))||(E==10&&flux==1)))return;
 // Original edge order matters for upward integer discount rounding.
 int w=1000;
 List seq{};
 for(int e=0;e<24;e++)seq[8*(e/8)+(e%2?r[e]:l[e])]=spins[e];
 for(int a:seq)if(a>=2)w=(w*(a==2?690:360)+999)/1000;
 nets[E][flux].push_back({spins,m,E<=6?min(forest(spins),chains(m)):0,dim,w});
}
void enumerate(int i,int E){
 if(i==12){split(0,E,0);return;}
 for(int j=evenodd[i];E+j<=10;j+=2){total[i]=j;enumerate(i+1,E+j);}
}
struct Desc { long sums[3]{},near[3]{},full=0,d=1;int h=0; };
void fuse(int j,int E,int flux){
 auto &left=nets[E][flux],&right=nets[12-E][flux];
 map<Code,Desc> table;
 for(const Net &a:left){
  Code mask=0;
  for(int i=0;i<24;i++)if(a.s[i])mask|=Code(7)<<(3*i);
  vector<Code> seen;
  for(const Net &b:right){
   vector<Code> words(1);int mincost=0;
   for(int i=0;i<24;i++){
    int u=a.s[i],v=b.s[i];if(!u&&!v)continue;
    int x=abs(u-v);mincost+=x;
    size_t n=words.size();
    for(int k=x+2;k<=u+v;k+=2)for(size_t z=0;z<n;z++)words.push_back(words[z]|(Code(k)<<(3*i)));
    for(size_t z=0;z<n;z++)words[z]|=Code(x)<<(3*i);
   }
   for(auto code:words){
    auto [it,newkey]=table.try_emplace(code);auto &d=it->second;
    if(newkey){
     int e=0;
     for(int i=0;i<24;i++){int x=int(code>>(3*i))&7;spins[i]=x;e+=x;d.d*=1+x;}
     assert(e%2==0&&e<=12);
     d.h=e/2;
     for(int v=0;v<8;v++)if(!invariant(v)){d.h=-1;break;}
    }
    if(d.h<0)continue;
    long q=a.dim*a.wt*b.dim*b.wt;
    d.full+=q;
    for(int i=0;i<3;i++)if(mincost<=6+2*i)d.near[i]+=q;
    seen.push_back(code);
   }
  }
  sort(seen.begin(),seen.end());seen.erase(unique(seen.begin(),seen.end()),seen.end());
  for(int i=0;i<3;i++){
   map<Code,Code> touched;
   for(auto q:seen)if(table.at(q).h<=3+i)touched[q&~mask]|=q;
   for(auto q:seen)if(table.at(q).h<=3+i)table.at(q).sums[i]+=a.wt*min(a.cap,a.mult*forest(a.s,touched.at(q&~mask)));
  }
 }
 long low[3][7]{},hi[3][7]{},all[7]{};
 for(auto &[key,d]:table)if(d.h>=0){
  int k=d.h;long den=1000*d.d;
  all[k]=max(all[k],(d.full-1)/den+1);
  for(int i=0;i<3;i++){
   low[i][k]=max(low[i][k],d.sums[i]);
   hi[i][k]=max(hi[i][k],(d.near[i]+den-1)/den);
  }
 }
 cout<<"fusion "<<j<<" "<<left.size()<<" "<<right.size()<<" "<<table.size();
 for(auto &row:low){cout<<" low";for(long x:row)cout<<" "<<x;}
 cout<<" near";for(auto &row:hi)for(long x:row)cout<<" "<<x;
 cout<<" pw";for(long x:all)cout<<" "<<x;cout<<endl;
}
int main(){
 int k=0;
 for(int i=0;i<3;i++)for(int x=0;x<8;x++)if(!(x>>i&1)){
  for(int a=0;a<2;a++){l[k]=x;r[k]=x|(1<<i);k++;}
 }
 for(int s=0;s<4096;s++){
  int odd=0;
  for(int i=0;i<12;i++)if((evenodd[i]=s>>i&1))odd^=(1<<l[2*i])|(1<<r[2*i]);
  if(!odd)enumerate(0,0);
 }
 for(auto &[key,n]:tally){
  cout<<"shell";for(auto x:key)cout<<" "<<x;cout<<" "<<n<<endl;
 }
 for(int i=0;i<8;i++)fuse(i,i<4?6:i<7?4:2,(1<<(i==7?1:i%4))-1);
}
