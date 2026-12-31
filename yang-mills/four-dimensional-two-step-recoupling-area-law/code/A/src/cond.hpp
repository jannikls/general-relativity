#include "base.hpp"
#include <flint/arb_hypgeom.h>
// Exhaust the Z2 cycle space by solving the seven tree links from the leaves.
int end0[24], end1[24], edge[8][6], deg[8], spin[24], tree[8], freeE[17];
using Key = array<int, 7>;
map<Key, array<long, 3>> grouped;
// Bounds on conditional expectation along one bivalent chain, scale 1e6.
// The selected links in one direction share no face unless adjacent
// across it. Check explicit common-face sets instead.
unsigned conflict[24];
void conflicts(){
  for(int x=0;x<8;x++)for(int i=0;i<3;i++)for(int j=0;j<i;j++){
    int p[]={x+8*i,x+8*j,(x^(1<<j))+8*i,(x^(1<<i))+8*j};
    for(int a:p)for(int b:p)conflict[a]|=1u<<b;
  }
}
long cost[6][11];
void prep(){
  conflicts();
  ifstream f("chains.rat");
  auto rational=[](string x){
    auto k=x.find('/');
    return pair(stol(x),k==string::npos?1L:stol(x.substr(k+1)));
  };
  for(int n=1;n<=5;n++)for(int k=0;k<=n;k++)for(int l=0;l<=n;l++){
    int i,j,h;string a,b,c;
    require(bool(f>>i>>j>>h>>a>>b>>c)&&i==n&&j==k&&h==l,"Racah record");
    auto [r,t]=rational(a);auto [u,v]=rational(b);auto [x,y]=rational(c);
    require(u*t==((n+k+l)%2?-r:r)*v&&x*v==u*y*(n+1)
             &&abs(x)<=y&&((k&&l)||x==y),"Racah eigenvalue");
  }
  cout<<"recoupling 90"<<endl;
  long coeff[]={1000,603,227,57,10,2};
  for(int l=1;l<=10;l++)
  for(int n=1;n<=5;n++){
    long k=1000000;
    for(int j=1;j<=n;j++){
      long c=1000000;
      for(int q=0;q<l;q++)c=(c*coeff[j]+999)/1000;
      k+=(2*j+1)*c;
    }
    cost[n][l]=k;
  }
}
int singlets(int v) {
  int n = 0, total = 0, maximal = 0;
  for (int e : edge[v])
    if (spin[e]) {
      n++;
      total += spin[e];
      maximal = max(maximal, spin[e]);
    }
  if (maximal * 2 > total || total % 2)
    return 0;
  if (n <= 3)
    return 1;
  int a[11] = {1};
  for (int e : edge[v])
    if (int s = spin[e]) {
      int b[11]{};
      for (int j = 0; j <= 10; j++)
        if (a[j])
          for (int i = abs(j - s); i <= j + s; i += 2)
            b[i] += a[j];
      copy(b, b + 11, a);
    }
  return a[0];
}
#include "fusion.hpp"
void tally(int energy, int charge) {
  int d[8]{}, seen = 0;
  long mult = 1, factor = 1;
  for (int i = 0; i < 8; i++) {
    int z = singlets(i);
    if (!z)
      return;
    mult *= z;
    for (int j : edge[i])
      if (spin[j])
        d[i]++;
  }
  struct Chain{int a,b; long w;};
  Chain chains[10];int nc=0;
  Key key{charge, energy};
  for (int e = 0; e < 24; e++)
    if (spin[e]) {
      require(spin[e] <= 5, "spin");
      key[1 + spin[e]]++;
    }
  for (int pass = 0; pass < 2; pass++)
    for (int x = 0; x < 8; x++) {
      if (!pass && d[x] == 2)
        continue;
      for (int j : edge[x])
        if (spin[j] && !(seen >> j & 1)) {
          int l = 0, v = x, e = j; unsigned links=0;
          while (e >= 0) {
            ++l; links|=1u<<e;
            seen |= 1 << e;
            v ^= end0[e] ^ end1[e];
            e = -1;
            if (d[v] == 2)
              for (int t : edge[v])
                if (spin[t] && !(seen >> t & 1))
                  e = t;
          }
          int chosen=0;
          while(links){
            int t=countr_zero(links);
            links&=~conflict[t];
            ++chosen;
          }
          chains[nc++]={x,v,cost[spin[j]][chosen]};
          long w = 1 + spin[j];
          factor *= w;
          if (!(l % 2))
            factor *= w;
        }
    }
  long chord=1;
  int color[8]={0,1,2,3,4,5,6,7};
  for(int n=5;n>=1;n--)
    for(int e=0;e<24;e++)if(spin[e]==n){
      int a=color[end0[e]],b=color[end1[e]];
      if(a==b)chord*=(n+1)*(n+1);
      else for(auto &c:color)if(c==b)c=a;
    }
  sort(chains,chains+nc,[](auto x,auto y){return x.w>y.w;});
  long sm=1000000*mult;
  iota(color,color+8,0);
  for(int j=0;j<nc;j++){
    auto [x,y,w]=chains[j];int a=color[x],b=color[y];
    if(a==b)sm=(sm*w+999999)/1000000;
    else for(auto &c:color)if(c==b)c=a;
  }
  auto &a = grouped[key];
  a[0] += mult;
  if(energy>0)record6(energy,min(chord,factor*mult),mult);
  a[1] += min(chord, factor * mult);
  a[2] += min(sm,1000000*min(chord, factor * mult));
}
void extras(int from, int energy, int charge) {
  tally(energy, charge);
  if (energy >= 10)
    return;
  for (int i = from; i < 24; i++) {
    spin[i] += 2;
    extras(i, energy + 2, charge);
    spin[i] -= 2;
  }
}
void enumerate() {
  prep();
  int f = 0;
  for (int e = 0; e < 24; e++) {
    int x = e % 8, y = x ^ (1 << (e / 8));
    end0[e] = x;
    end1[e] = y;
    edge[x][deg[x]++] = e;
    edge[y][deg[y]++] = e;
    if (x > 0 && y == (x & (x - 1)))
      tree[x] = e;
    else
      freeE[f++] = e;
  }
  require(f == 17, "rank");
  for (int m = 0; m < (1 << 17); m++) {
    int weight = popcount(unsigned(m)), boundary = 0, flux = 0;
    if (weight > 10)
      continue;
    for (int j = 0; j < 17; j++) {
      int e = freeE[j];
      spin[e] = (m >> j) & 1;
      if (spin[e])
        boundary ^= (1 << end0[e]) | (1 << end1[e]);
    }
    for (int x = 7; x > 0; x--) {
      int e = tree[x];
      spin[e] = (boundary >> x) & 1;
      if (spin[e]) {
        ++weight;
        boundary ^= (1 << x) | (1 << end1[e]);
      }
    }
    require(!boundary && !(weight % 2), "parity");
    if (weight > 10)
      continue;
    for (int j = 0; j < 24; j++)
      if (spin[j] && end0[j] > end1[j])
        flux ^= 1 << (j / 8);
    extras(0, weight, popcount(unsigned(flux)));
  }
  long h[11]{};
  for (auto &[key, a] : grouped) {
    cout << "shell";
    for (int i : key)
      cout << " " << i;
    cout << " " << a[0] << " " << a[1] << " " << a[2] << '\n';
    if (!key[0])
      h[key[1]] += a[0];
  }
  require(grouped.size() == 79 && h[4] == 54 && h[6] == 368 && h[8] == 6423 &&
              h[10] == 74712,
          "multiplicities");
}
