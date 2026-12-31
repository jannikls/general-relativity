#pragma once
#include "multimesh.hpp"
#include <complex>
#include <limits>
#include <cfenv>
using ZD=complex<double>;
double nearval(const B& v){
 double d=v.guess();require(abs(d)<512 && bound(v-realball(d))<realball(1e-12));return d;
}
ZD nearval(const C&v){return ZD(nearval(v.real()),nearval(v.imag()));}
double up(const B&v){
 double x=arf_get_d(arb_midref(upper(v).x),ARF_RND_CEIL);
 require(x>=0&&isfinite(x));return x;
}
struct Quick {
 struct Node {ZD z,z2,p,q; double dp,dq,p0,q0;};
 vector<Node> nodes;
 B H; double hi,lo;
 Quick(int h,int N):H(cosh(B(h)/1000)){
  require(N>0&&N%2==0&&N<=4096&&numeric_limits<double>::is_iec559&&fegetround()==FE_TONEAREST);
  Mesh g(h,N);hi=up(g.dx);lo=arf_get_d(arb_midref(lower(g.dx).x),ARF_RND_FLOOR);require(lo>0);
  for(auto&w:g.nodes)nodes.push_back({nearval(w.z),nearval(w.z2),nearval(w.p),nearval(w.q),up(w.Dp),up(w.Dq),up(sqrt(w.Dp/(2*(2+H)))),up(sqrt(w.Dq/(2*(2+H))))});
 }
};
const Quick& quick(int h,int n){
 thread_local map<pair<int,int>,Quick> table;
 return table.try_emplace(make_pair(h,n),h,n).first->second;
}
