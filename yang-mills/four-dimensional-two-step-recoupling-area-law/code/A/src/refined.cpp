// Adapted from vertex construction. Uses a directional derivative and 1 x 2 trials.
#include "weights.hpp"
map<int, Table> A, B;
map<int, R> chords;
bool verbose = false;
R four(const W &x, const W &y, Table &t) {
  R P = x.u;
  R low = 4 * x.through(y) + 4 * ln(1 + 384 * p4(x.u) * sq(3 * P) + 768 * power(x.u,6) * sq(3*sq(P)));
  bool hasK=t.count("ZZn");
  R c = hasK?power(y.c, 24) * (1 + t.at("ZZn") + t.at("ZTCL")):R(0);
  R g[4],rms[4],fourth[4];
  for (int f = 0; f < 4; f++) {
    string a = to_string(f);
    int cut = array{4, 2, 4, 0}[f];
    R near = f < 3 ? t.at("N" + a) : R(0), best = 1000000000;
    for (int w = hasK?cut:24; w <= 24; w++) {
      R d, k, e, c4;
      for (int j = cut + 1; j <= 24; j++) {
        string z = a + "_" + to_string(j);
        if (t.count("D" + z)) {
          if(j<=w){
            R D=t.at("D"+z),E=t.at("R"+z);
            inc(d,D);inc(e,E);inc(c4,small(sqrt(D*E),t.at("Q"+z)));
          }
          else
            inc(k, t.at("K" + z));
        }
      }
      R z=sqrt(c*k);
      // Near and the kernel remainder are uniform. Use the first
      // four moment bounds of the resolved shell sum separately.
      R N=near+z,H=small(e,c4);
      R mom=root(p4(N)+4*power(N,3)*H+6*sq(N*H)+4*N*H*sq(c4)+p4(c4),4);
      best=small(best,d+z);
      if(w==(hasK?cut:24)){best=d+z;rms[f]=e+z;fourth[f]=mom;}
      rms[f]=small(rms[f],e+z);fourth[f]=small(fourth[f],mom);
    }
    g[f]=near+best;inc(rms[f],near);
  }
  for(auto p:{g,rms,fourth})inc(p[0],t.at("G0"));
  R v[2];
  for (int j = 0; j < 2; j++) {
    R rem = pos(t.at("np") + t.at("pl") - x.exact[0]);
    R a = small(y.amp(x, 0, j) + rem, t.at("np") + t.at("pl"));
    v[j] = sq(sqrt(sq(a) + t.at("gg")) + t.at("fa"));
  }
  require(arb_le(v[1].v,v[0].v),"worst twist");
  R far=t.at("V6")+t.at("V0"),S[4],plain[4],mean,maxS;
  for(int k=0;k<4;k++){
    R T=1+t.at("Zn")+t.at("TCL")-6*k*p4(x.u);
    R a=16*((3-k)*v[0]+k*v[1])+t.at("Vo"),u=a+far;
    R L=p4(T)+4*sq(T)*u+2*sq(u);
    auto err=[&](R b,R *h){
      R Q=sq(sqrt(a*t.at("row"))+sqrt(far*b));
      return 4*(T+b)*Q+p4(h[0])+6*p4(h[1])+12*p4(h[2])+8*p4(h[3]);
    };
    S[k]=L+err(g[0],g);plain[k]=L;maxS=peak(maxS,S[k]);
    if(!k)mean=err(rms[0],fourth);
  }
  auto dbl=[](R *s){
    R sum;
    for(int k=0;k<2;k++)inc(sum,(1+k)*sq((sq(s[k])+4*sq(s[k+1])+4*sq(s[k+2]))/9));
    return sum/3;
  };
  R U=dbl(plain)+4*power(maxS,3)*mean;
  R top=2*ln(small(U,dbl(S)));
  if(verbose)cout<<" old "<<ceil12(2*ln(dbl(S))-low)<<" base "<<ceil12(2*ln(dbl(plain))-low)<<" rms "<<ceil12(rms[0])<<" fourth "<<ceil12(fourth[1]);
  if (verbose) {
    cout << " g";
    for (auto h : g)
      cout << " " << ceil12(h);
    cout << " P " << ceil12(P) << " top " << ceil12(top) << " low "
         << ceil12(low);
  }
  return hi(top - low);
}
long cell(int d, int l, int r, int a, int b) {
  auto &x = weight(l);
  auto &y = weight(r);
  auto &m = (d == 3 ? A : B);
  auto t = (!a || r == b)
               ? m.at(b)
               : blend(m.at(a), m.at(b), weight(a).theta(weight(b), y));
  return ceil12(d == 3 ? box3(x, y, t) - x.through(y) : four(x, y, t));
}

int main(int argc,char**argv){
 Precision bits(stoi(argv[1]));init();
 cout<<"precision "<<precision<<endl;
 B[2370000]=read4(2370);B[2400000]=read4(2400);
 B[2430000]=read4(2430);
 for(int b:{2370,2400,2430}){
  ifstream f(to_string(b)+"-rms.txt");int i,j,n=0;long e;
  while(f>>i>>j>>e){B[b*1000]["R"+to_string(i)+"_"+to_string(j)]=q(e,100000000000000L);n++;}
  require(n==79,"Fourier table");
  ifstream q4(to_string(b)+"-quart.txt");n=0;
  while(q4>>i>>j>>e){B[b*1000]["Q"+to_string(i)+"_"+to_string(j)]=q(e,100000000000000L);n++;}
  require(n==79,"quartic table");
 }
 require(weight(2430000).u*weight(2430000).beta<1,"pressure guard");
 for(int b:{2385391,2400000,2430000}){
  verbose=true;cout<<"probe "<<b;
  long cost=cell(4,b-10,b,b<=2400000?2370000:2400000,b<=2400000?2400000:2430000);
  cout<<" cost "<<cost<<endl;verbose=false;
 }
 int l=2385391;
 for(int node:{2400000,2430000}){
  require(l==2385391||l==node-30000,"join");
  for(int step:{500,100,10,1}){
   while(l<node){
    int r=min(node,l+step);
    long cap=cell(4,l,r,node-30000,node);
    if(cap>54300000000L){cout<<"reject "<<l<<" "<<r<<" "<<cap<<endl;break;}
    cout<<"add "<<l<<" "<<r<<" "<<cap<<endl;l=r;
   }
  }
 }
 cout<<"end "<<l<<endl;
}
