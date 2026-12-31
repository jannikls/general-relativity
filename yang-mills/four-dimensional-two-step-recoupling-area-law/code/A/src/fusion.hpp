#pragma once
#include <unordered_map>
// Energy six on both sides. Pair fixed link labels before estimating the norm.
using Word=__uint128_t;
struct Hash{size_t operator()(Word x)const{return size_t(x)^size_t(x>>64)*0x9e3779b97f4a7c15ULL;}};
struct Network{array<unsigned char,24> a;long norm,mult,dim,wt;Word mask;};
vector<Network> shells[6][8];
long ceiling6[8][3][7]{},pw6[8][7]{},near6[8][3][7]{};
void record6(int energy,long norm,long m){
 Network p{};p.dim=1;p.wt=1000;p.norm=norm;p.mult=m;
 int f=0;for(int e=0;e<24;e++){
   if(end0[e]>end1[e]&&(spin[e]&1))f^=1<<(e/8);
   p.a[e]=spin[e];p.dim*=1+spin[e];if(spin[e])p.mask|=Word(7)<<(3*e);
   if(spin[e]>=2)p.wt=(p.wt*(spin[e]==2?690:360)+999)/1000;
 }
 shells[energy/2][f].push_back(p);
}
struct Count{
 long sum[3]={},near[3]={},ratio=0,dim=1;int energy=-1;
};
using Census=unordered_map<Word,Count,Hash>;
void fuse6(Census &C,vector<Word>&keys,const Network &a,const Network &b,int e,int E,Word x,int minE){
 while(e<24&&!(a.a[e]||b.a[e]))e++;
 if(e==24){
  auto &z=C[x];
  if(z.energy==-1){
   int t[8]={},h[8]={};
   for(int l=0;l<24;l++){
    int n=int((x>>(3*l))&7);z.dim*=n+1;
    for(int k:{end0[l],end1[l]}){t[k]+=n;h[k]=max(h[k],n);}
   }
   z.energy=E;
   for(int k=0;k<8;k++)if(t[k]%2||t[k]<2*h[k])z.energy=-2;
  }
  if(z.energy==-2)return;
  long cost=a.dim*b.dim*a.wt*b.wt;
  z.ratio+=cost;
  for(int i=0;i<3;i++)if(minE<=6+2*i)z.near[i]+=cost;
  keys.push_back(x);return;
 }
 int u=a.a[e],v=b.a[e];
 for(int j=abs(u-v);j<=u+v;j+=2)fuse6(C,keys,a,b,e+1,E+j,x|(Word(j)<<(3*e)),minE+abs(u-v));
}
// On averaging unobserved links, the density on a forest is Haar.
long overlap(const Network &a,Word mask){
 int c[8];iota(c,c+8,0);
 long cost=a.mult;
 for(int k=3;k>0;k--)for(int e=0;e<24;e++)if(a.a[e]==k&&((mask>>(3*e))&7)){
   int l=c[end0[e]],r=c[end1[e]];
   if(l==r)cost*=(k+1)*(k+1);
   else for(int &v:c)if(v==r)v=l;
 }
 return min(cost,a.norm);
}
void fusion6(){
 for(int j=0;j<=7;j++){
  int E=j<4?6:j==7?2:4,F=12-E;
  int f=j<4?j:j==7?1:j-4;
  auto &s=shells[E/2][(1<<f)-1],&other=shells[F/2][(1<<f)-1];Census C;
  for(auto &a:s){
    vector<Word> keys;
    for(auto &b:other)fuse6(C,keys,a,b,0,0,0,0);
    sort(keys.begin(),keys.end());keys.erase(unique(keys.begin(),keys.end()),keys.end());
    for(int i=0;i<3;i++){
     unordered_map<Word,Word,Hash> seen;
     for(Word x:keys)if(C.at(x).energy<=6+2*i)seen[x&~a.mask]|=x;
     for(Word x:keys){
      auto &z=C.at(x);if(z.energy>6+2*i)continue;
      z.sum[i]+=a.wt*overlap(a,seen.at(x&~a.mask));
     }
    }
  }
  cout<<"fusion "<<j<<" "<<s.size()<<" "<<other.size()<<" "<<C.size();
  for(auto &[x,z]:C)if(z.energy>=0){
    int h=z.energy/2;require(h<=6&&z.energy%2==0,"energy");
    long d=z.dim;
    auto &r=pw6[j][h];r=max(r,(z.ratio+d*1000-1)/(d*1000));
    for(int i=0;i<3;i++){auto &v=ceiling6[j][i][h];v=max(v,z.sum[i]);
      auto &k=near6[j][i][h];k=max(k,(z.near[i]+d*1000-1)/(d*1000));}
  }
  for(auto &a:ceiling6[j]){cout<<" low";for(long v:a)cout<<" "<<v;}
  cout<<" near";for(auto &a:near6[j])for(long v:a)cout<<" "<<v;cout<<" pw";for(long v:pw6[j])cout<<" "<<v;cout<<endl;
 }
}
