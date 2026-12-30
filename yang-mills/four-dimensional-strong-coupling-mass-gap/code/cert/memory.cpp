#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include "ball.inc"
using namespace std;
using U=uint64_t;
using Word=array<uint16_t,R-1>;
struct Hash{
 size_t operator()(const Word& a)const{
    U h=0;
    for(int i:a){if(!i)break;h=h*65537+i;}
    return h^(h>>21);
 }
};
int main(){
 static_assert(N<65535);
 // positive identifiers, zero terminator. Identify histories by the full word.
 unordered_map<Word,int,Hash> book;
 vector<Word> words;
 vector<array<int,5>> rows;
 auto add=[&](Word w){
    Word best=w;
    for(int g=7;g<23;g++){
       int i=0;
       while(i<R-1&&w[i]&&A[w[i]-1][g]+1==best[i])i++;
       if(i==R-1||!w[i]||A[w[i]-1][g]+1>best[i])continue;
       while(i<R-1&&w[i]){best[i]=A[w[i]-1][g]+1;i++;}
    }
    auto [p,ok]=book.emplace(best,int(words.size()));
    if(ok)words.push_back(best);
    return p->second;
 };
 for(int i=1;i<=6;i++)add(Word{uint16_t(i+1)});
 size_t init=words.size();
 for(size_t j=0;j<words.size();j++){
    Word w=words[j];array<int,5> row{};int t=0;
    for(int v=1;v<=6;v++)if(v+1!=w[0]){
        Word out{uint16_t(A[0][v]+1)};
        int r=0;
        for(int i=0;i<R-1&&w[i];i++){
            int u=A[w[i]-1][v];
            if(u==N||u<0||A[u][0]+i+2>R)break;
            if(!u)r++;
            if(i+1<R-1)out[i+1]=u+1;
        }
        if(r>3||words.size()>10000000)throw runtime_error("capacity");
        row.at(t++)=4*add(out)+r;
    }
    if(t!=5)throw runtime_error("reverse");
    rows.push_back(row);
 }
 cout<<"memory "<<R<<" states "<<rows.size()<<" starts "<<init<<endl;
 words.clear();book.clear();
 constexpr U B=1000000000000ULL;
 // c/u <= 103/100. Multiply by 2/(2+r) on a revisit.
 constexpr int scale[]={3000,2060,1545,1236};
 for(int power:{1,2}){
 cout<<"power "<<power<<endl;
 vector<U> f(rows.size(),B),g(rows.size());
 for(int k=1;k<=37;k++){
    if(k==37){
      // f is the new iterate, g the previous one.
      vector<U> previous=g;
      U quotient=0;
      for(size_t j=0;j<f.size();j++){
        U sum=0;
        for(int a:rows[j])sum+=U(power==1?scale[a%4]:(scale[a%4]*scale[a%4]+2999)/3000)*f[a/4];
        U next=(sum+14999)/15000;
        quotient=max(quotient,U((__uint128_t(next)*100000000+f[j]-1)/f[j]));
      }
      cout<<"quotient 37 "<<quotient<<endl;
      for(int initial:{36,35}){
        if(initial==35)f=previous;
        U hi=*max_element(f.begin(),f.end());
        cout<<"loss_base iterate="<<initial<<" maximum="<<hi<<endl;
      for(auto& x:f)x=hi-x;
      for(int l=1;l<=13;l++){
        for(size_t j=0;j<f.size();j++){
          U s=0;for(int a:rows[j])s+=U(power==1?scale[a%4]:(scale[a%4]*scale[a%4]+2999)/3000)*f[a/4];
          g[j]=(s+14999)/15000;
        }
        f.swap(g);
        cout<<"loss "<<initial<<" "<<l<<" "<<*max_element(f.begin(),f.end())<<endl;
      }
      }
      break;
    }
    U hi=0,lo=B,q=0;
    for(size_t j=0;j<f.size();j++){
       U s=0;for(int a:rows[j])s+=U(power==1?scale[a%4]:(scale[a%4]*scale[a%4]+2999)/3000)*f[a/4];
       g[j]=(s+14999)/15000;
       if(!g[j]||g[j]>f[j])throw runtime_error("Perron");
       hi=max(hi,g[j]);lo=min(lo,g[j]);
       if(k%5==0||k==36)q=max(q,U((__uint128_t(g[j])*100000000+f[j]-1)/f[j]));
    }
    if(k%5==0||k==36)cout<<"step "<<k<<" "<<lo<<" "<<hi<<" "<<q<<endl;
    f.swap(g);
 }
}
}
