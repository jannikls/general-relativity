// Real Arb Taylor integration of TWO regular polar columns, general k and ell. 
// y = (h, (c,t,f,p,w,j,v,m) x 2), z independent. See the accompanying manuscript.
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <array>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
constexpr int P=448,N=17,NC=256;
#ifndef ORDER
#define ORDER 44
#endif
void check(bool b){if(!b)throw runtime_error("enclosure failed");}
struct A{
 arb_t a;
 A(long n=0){arb_init(a);arb_set_si(a,n);}
 A(const A& t){arb_init(a);arb_set(a,t.a);}
 ~A(){arb_clear(a);}
 A& operator=(const A& t){arb_set(a,t.a);return *this;}
 A operator+(const A& t)const{A o;arb_add(o.a,a,t.a,P);return o;}
 A operator-(const A& t)const{A o;arb_sub(o.a,a,t.a,P);return o;}
 A operator*(const A& t)const{A o;arb_mul(o.a,a,t.a,P);return o;}
 A operator/(const A& t)const{A o;arb_div(o.a,a,t.a,P);return o;}
 A mag()const{A o;arb_abs(o.a,a);arb_get_abs_ubound_arf(arb_midref(o.a),a,P);mag_zero(arb_radref(o.a));return o;}
 bool lt(const A& t)const{return arb_lt(a,t.a);}
 void print(int n=22)const{char *s=arb_get_str(a,n,ARB_STR_MORE);cout<<s;flint_free(s);}
};
using State=array<A,N>;
A pow2(int e){A x(1);arb_mul_2exp_si(x.a,x.a,e);return x;}
struct Node{
 char op;int i,j;
 arb_ptr c;
 Node(char op,int i=0,int j=0):op(op),i(i),j(j),c(_arb_vec_init(NC+1)){}
};
vector<Node> graph;
struct X{
 int id;
 X(char op,int i,int j){id=graph.size();graph.emplace_back(op,i,j);}
 X(A x):X('k',0,0){arb_set(at(0),x.a);}
 X(int n):X(A(n)){}
 arb_ptr at(int n)const{return graph[id].c+n;}
 X operator+(X b)const{return X('+',id,b.id);}
 X operator-(X b)const{return X('-',id,b.id);}
 X operator*(X b)const{if(graph[id].op=='k')return X('m',id,b.id);if(graph[b.id].op=='k')return X('m',b.id,id);return X('*',id,b.id);}
 X inv()const{return X('/',id,0);}
};
void eval(int n){
 for(auto& u:graph){
  arb_ptr a=graph[u.i].c,b=graph[u.j].c,c=u.c+n;
  switch(u.op){
   case '+':arb_add(c,a+n,b+n,P);break;
   case '-':arb_sub(c,a+n,b+n,P);break;
   case 'm':arb_mul(c,a,b+n,P);break;
   case '*':arb_dot(c,nullptr,0,a,1,b+n,-1,n+1,P);break;
   case '/':if(!n)arb_inv(c,a,P);else{
    arb_dot(c,nullptr,1,a+1,1,u.c+n-1,-1,n,P);
    arb_div(c,c,a,P);
   }break;
  }
 }
}
int ell,L,order; A Q,K;
struct Flow{
 State err{};
 X z{'x',0,0};vector<X> Y,F;
 Flow(A lam,bool origin){
  for(int i=0;i<N;i++)Y.emplace_back('x',0,0);
  X k(K),q(Q),beta(A(1)-Q),s(lam),I(A(1)/(A(1)-Q-lam));
  X h=Y[0],d=X(1)-z,G=X(1)+q-d*(k+h)*(k+h),B=X(2)-G;
  X H=z*k+(z-G)*h,M=G*(h*h-G+1),R=(origin?d*B:z*d*B).inv(),E=z*(s+1)-G;
  F.push_back(H*R);
  for(int i:{1,9}){
   X c=Y[i],t=Y[i+1],f=Y[i+2],p=Y[i+3],w=Y[i+4],j=Y[i+5],v=Y[i+6],m=Y[i+7];
   X U=G*(X(L*(L-2)/4)*c+X(L/2+1)*m)-X(L/2)*(j+X(4)*w),V=U-G*v,W=d*p-v*H*I;
   F.push_back(d*t*R);
   F.push_back((E*t+z*s*c+X(2)*j+X(4)*w-X(2)*G*m)*R);
   F.push_back(W*R);
   F.push_back((E*p+(z*s+G*L)*f-X(L)*h*w-U*h+
     (v*((z*(k+h)*(k+h)-beta+s)*H+z*B*(k+h)-M*h)+V*H)*I)*R);
   F.push_back(d*(B*w+j)*R);
   F.push_back((G*(d*(X(L/2-1)*t-X(2)*m+X(4)*h*f)+X(2)*h*W)-d*(G+1-h*h)*j)*R);
   F.push_back(d*V*R);F.push_back(X(2)*h*W*R);
  }
 }
 ~Flow(){for(auto& u:graph)_arb_vec_clear(u.c,NC+1);graph.clear();}
 void set(const A& x,const State& y){
  arb_set(z.at(0),x.a);arb_one(z.at(1));
  for(int i=0;i<N;i++)arb_set(Y[i].at(0),y[i].a);
 }
 State center(A start){
  arb_mat_t M,J,b,v;
  arb_mat_init(M,N,N);arb_mat_init(J,N,N);arb_mat_init(b,N,1);arb_mat_init(v,N,1);
  State y{};set(0,y);eval(0);
  for(int j=0;j<N;j++){
   arb_zero(z.at(1));arb_one(Y[j].at(1));eval(1);
   for(int i=0;i<N;i++)arb_set(arb_mat_entry(M,i,j),F[i].at(1));
   arb_zero(Y[j].at(1));
  }
  arb_one(z.at(1));
  for(int n=1;n<=NC;n++){
   eval(n);
   if(n==ell){
    // h_ell from its uncoupled row, the two freely normalized columns.
    arb_div_ui(Y[0].at(n),F[0].at(n),n+1,P);
    int seeds[]={0,0,2,2*ell,0,0,0,0, 2,2*ell,0,0,ell,ell*(ell-1),-L,0};
    for(int i=1;i<N;i++)arb_set_si(Y[i].at(n),seeds[i-1]);
    for(int i=1;i<N;i++)arb_mul_2exp_si(Y[i].at(n),Y[i].at(n),-1);
   }else{
    arb_mat_neg(J,M);
    for(int i=0;i<N;i++){
     arb_add_ui(arb_mat_entry(J,i,i),arb_mat_entry(J,i,i),n,P);
     arb_set(arb_mat_entry(b,i,0),F[i].at(n));
    }
    check(arb_mat_solve(v,J,b,P));
    for(int i=0;i<N;i++)arb_set(Y[i].at(n),arb_mat_entry(v,i,0));
   }
   eval(n);
   for(int i=0;i<N;i++){
    A t;arb_mul_ui(t.a,Y[i].at(n),n,P);check(arb_overlaps(t.a,F[i].at(n)));
   }
  }
  arb_mat_clear(M);arb_mat_clear(J);arb_mat_clear(b);arb_mat_clear(v);
  for(int i=0;i<N;i++){
   A bound;
   for(int n=NC;n>=1;n--){
    A c;arb_set(c.a,Y[i].at(n));bound=(bound+c.mag())*pow2(-7);y[i]=(y[i]+c)*start;
   }
   check(bound.lt(pow2(-7)));
   arb_add_error_2exp_si(y[i].a,-490);
  }
  return y;
 }
 State series(A x,const State& y,A step,bool remainder){
  set(x,y);
  for(int n=0;n<order;n++){
   eval(n);
   for(int i=0;i<N;i++)arb_div_ui(Y[i].at(n+1),F[i].at(n),n+1,P);
  }
  State out;
  for(int i=0;i<N;i++){
   if(remainder){
    A a;arb_set(a.a,Y[i].at(order));arb_pow_ui(out[i].a,step.a,order,P);out[i]=out[i]*a;
   }else{
    for(int n=order-1;n>=0;n--){A a;arb_set(a.a,Y[i].at(n));out[i]=out[i]*step+a;}
   }
   check(arb_is_finite(out[i].a));
  }
  return out;
 }
 bool advance(A x,State& y,A step){
  State tube=y;
  A seg=step/2;A half=seg;arb_add_error(seg.a,half.a);
  for(int rep=0;rep<24;rep++){
   set(x+seg,tube);eval(0);bool ok=true;
   for(int i=0;i<N;i++){
    A a;arb_set(a.a,F[i].at(0)); A w=y[i]+seg*a;
    if(!arb_is_finite(w.a))return false;
    if(!arb_contains(tube[i].a,w.a)){
     ok=false;arb_union(tube[i].a,tube[i].a,w.a,P);

     mag_mul_2exp_si(arb_radref(tube[i].a),arb_radref(tube[i].a),1);
    }
   }
   if(ok){
    State e=series(x+seg,tube,step,true),v=series(x,y,step,false);
    err=e;
    for(int i=0;i<N;i++)y[i]=v[i]+e[i];
    return true;
   }
  }return false;
 }
};
#include "curvature.inc"
int main(int argc,char** argv){
 check(argc==5 || argc==6);
 bool profile=argc==6 && string(argv[5])!="pair";
 bool pair=argc==6&&!profile;
 A mix;
 if(profile)check(!arb_set_str(mix.a,argv[5],P));
 Q=A(1)/atoi(argv[1]);arb_sqrt(K.a,Q.a,P);
 order=atoi(argv[1])==4?68:ORDER;
 ell=atoi(argv[2]);L=ell*(ell+1);
 A lam,rad;
 check(!arb_set_str(lam.a,argv[3],P)&&!arb_set_str(rad.a,argv[4],P));
 arb_add_error(lam.a,rad.a);
 A z=pow2(-9);State y;
 {Flow f(lam,true);y=f.center(z);if(profile)cover(f,0,z,lam,mix,true);}
 Flow f(lam,false);
 int n=0;
 while((A(1)-z).mag().lt(pow2(-112))==false){
  if(profile){
   sample(z,y,lam);
   if((A(1)-z).lt(pow2(-34)))break;
  }
  if(pair && (n==0||A(1).lt(A(4)*z))){
    sample(z,y,lam);
    if(n)return 0;
  }
  A step=(z.lt(A(1)/2)?z:A(1)-z)/10;
  if(profile&&A(1).lt(step*A(128)))step=pow2(-7);
  while(!f.advance(z,y,step)){step=step/2;check(pow2(-130).lt(step));}
  if(profile)cover(f,z,step,lam,mix,false);
  z=z+step;
  ++n;
 }
 cout<<flint_version<<" "<<n<<endl;
 (A(1)-z).print(75);cout<<endl;
 for(auto& a:y){a.print(75);cout<<endl;}
}
