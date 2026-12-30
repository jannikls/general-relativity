#pragma once
#include "ball.hpp"
#include <flint/arb_hypgeom.h>
using V=vector<B>;
using Hess=vector<V>;
struct Node{
 B val,adj,fa,fb,second;
 int a=-1,b=-1;
 bool cross=false;
 vector<pair<int,B>> g;
};
static vector<Node> tape;
struct Expr{
 int i=-1;
 Expr()=default;
 Expr(B v,int k=-1){
  if(k<0&&arb_is_zero(v.x))return;
  i=int(tape.size());tape.emplace_back();tape[i].val=v;
  if(k>=0)tape[i].g.emplace_back(k,1);
 }
 Expr(int v):Expr(B(v)){}
 B value()const{return i<0?B(0):tape[i].val;}
};
Expr op(Expr a,Expr b,B v,B fa,B fb,B dd,bool cross){
 Expr z;z.i=int(tape.size());tape.emplace_back();Node&u=tape.back();
 u.val=v;u.a=a.i;u.b=b.i;u.fa=fa;u.fb=fb;u.second=dd;u.cross=cross;
 auto add=[&](int i,B w){
  if(i<0)return;
  for(auto &e:tape[i].g){
   auto p=find_if(u.g.begin(),u.g.end(),[&](auto&j){return j.first==e.first;});
   if(p==u.g.end())u.g.emplace_back(e.first,w*e.second);
   else arb_addmul(p->second.x,w.x,e.second.x,bits);
  }
 };
 add(a.i,fa);add(b.i,fb);return z;
}
Expr operator+(Expr a,Expr b){
 if(a.i<0)return b;
 if(b.i<0)return a;
 return op(a,b,a.value()+b.value(),1,1,0,false);
}
Expr operator-(Expr a,Expr b){
 if(b.i<0)return a;
 return op(a,b,a.value()-b.value(),1,-1,0,false);
}
Expr operator*(Expr a,Expr b){
 if(a.i<0||b.i<0)return {};
 return op(a,b,a.value()*b.value(),b.value(),a.value(),1,true);
}
Expr mul(B c,Expr a){
 if(a.i<0||arb_is_zero(c.x))return {};
 return op(a,{},a.value()*c,c,0,0,false);
}
Expr inv(Expr a){
 B u=1/a.value();return op(a,{},u,-sq(u),0,2*u*sq(u),false);
}
Expr sq(Expr a){ // metric volume square root
 B u=sqrt(a.value());return op(a,{},u,1/(2*u),0,-1/(4*u*a.value()),false);
}
Hess derive(Expr z,int n,V&grad){
 Hess H(n,V(n));grad=V(n);
 for(auto&e:tape[z.i].g)grad[e.first]=e.second;
 tape[z.i].adj=1;
 for(int k=z.i;k>=0;k--){
  auto&u=tape[k];if(arb_is_zero(u.adj.x))continue;
  if(u.a>=0)arb_addmul(tape[u.a].adj.x,u.adj.x,u.fa.x,bits);
  if(u.b>=0)arb_addmul(tape[u.b].adj.x,u.adj.x,u.fb.x,bits);
  if(arb_is_zero(u.second.x))continue;
  B w=u.adj*u.second;
  for(auto&[i,a]:tape[u.a].g){
   B q=w*a;
   for(auto&[j,b]:tape[u.cross?u.b:u.a].g){
    arb_addmul(H[i][j].x,q.x,b.x,bits);
    if(u.cross)arb_addmul(H[j][i].x,q.x,b.x,bits);
   }
  }
 }
 return H;
}
