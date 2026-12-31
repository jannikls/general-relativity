#pragma once
#include "multijob.hpp"
B hull(B a,B b){B t;arb_union(t.x,a.x,b.x,bits);return t;}
B cosball(B t){B r;arb_cos(r.x,t.x,bits);return r;}
B sinball(B t){B r;arb_sin(r.x,t.x,bits);return r;}
#include <map>
struct Mesh{
 int n; B dx,H;
 struct Node {C z,z2,p,q;B Dp,Dq;};
 vector<Node> nodes;
 Mesh(int h,int N):n(N),dx(2*PI()/n),H(cosh(B(h)/1000)){
  B sh=sinh(B(h)/1000);
  for(int j=0;j<n;j++){
   B u,v;arb_sin_cos_pi(u.x,v.x,(B(2*j)/n).x,bits);
   C z(H*v,sh*u);
   B next;arb_cos_pi(next.x,(B(2*(j+1))/n).x,bits);
   // |1 +/- z|=cosh(height) +/- cos x
   nodes.push_back({z,sqr(z),1/(2*(1-z)),1/(2*(1+z)),
     (2+H)/(2*sqr(H-large(v,next))),(2+H)/(2*sqr(H+small(v,next)))});
  }
 }
};
const Mesh& grid(int h,int n){
 thread_local map<pair<int,int>,Mesh> table;
 auto key=make_pair(h,n);auto it=table.find(key);
 if(it==table.end())it=table.emplace(key,Mesh(h,n)).first;
 return it->second;
}

thread_local int spin2;
B sp(){return B(spin2)/2;}
B half(int x){return B(x)/2;}
