// Independent outgoing-null evolution of the fields themselves.
// Project each RK stage to its dyadic midpoint. This is a convergence
// experiment, not an enclosure of PDE truncation or accumulated rounding.
#include <flint/acb.h>
#include <flint/arb.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <chrono>
#include <cassert>
using namespace std;
int prec;
struct R{
 arb_t a;
 R(int i=0){arb_init(a);arb_set_si(a,i);}
 R(const R& b){arb_init(a);arb_set(a,b.a);}
 R& operator=(const R& b){arb_set(a,b.a);return *this;}
 ~R(){arb_clear(a);}
 void read(istream& f){string s;f>>s;if(!f||arb_set_str(a,s.c_str(),prec))abort();arb_get_mid_arb(a,a);}
};
struct Z{
 acb_t a;
 Z(){acb_init(a);}
 Z(const Z&b){acb_init(a);acb_set(a,b.a);}
 Z& operator=(const Z&b){acb_set(a,b.a);return *this;}
 ~Z(){acb_clear(a);}
 void mid(){acb_get_mid(a,a);}
 void madd(const Z& x,const R& y){acb_addmul_arb(a,x.a,y.a,prec);}
 double norm2()const{double x=arf_get_d(arb_midref(acb_realref(a)),ARF_RND_NEAR),y=arf_get_d(arb_midref(acb_imagref(a)),ARF_RND_NEAR);return x*x+y*y;}
};
Z operator+(const Z&x,const Z&y){Z v;acb_add(v.a,x.a,y.a,prec);return v;}
Z operator-(const Z&x,const Z&y){Z v;acb_sub(v.a,x.a,y.a,prec);return v;}
Z operator*(const Z&x,const Z&y){Z v;acb_mul(v.a,x.a,y.a,prec);return v;}
Z operator*(const Z&x,const R&y){Z v;acb_mul_arb(v.a,x.a,y.a,prec);return v;}
R operator*(const R&x,const R&y){R t;arb_mul(t.a,x.a,y.a,prec);return t;}
R frac(int a,int b){R x(a);arb_div_si(x.a,x.a,b,prec);return x;}
using V=vector<Z>;
struct Node{R fac,y,b,v,l,dx,dxx; R coeff[24];};
int N,n,L,law,aa[24],bb[24];vector<R>D,I;vector<Node> g;
static_assert(sizeof(R)==sizeof(arb_struct)&&sizeof(Z)==sizeof(acb_struct));
void dot(Z&z,const R* w,const Z*v,const Z*start=nullptr,int minus=0){
 arb_dot(acb_realref(z.a),start?acb_realref(start->a):nullptr,minus,w->a,1,acb_realref(v->a),2,n,prec);
 arb_dot(acb_imagref(z.a),start?acb_imagref(start->a):nullptr,minus,w->a,1,acb_imagref(v->a),2,n,prec);
 z.mid();
}
void integral(V&u,const V&t,const Z&init){
 Z carry=init;
 for(int k=0;k<L;k+=n){
  for(int j=0;j<n;j++)dot(u[k+j],&I[n*j],&t[k],&carry,1);
  carry=u[k+n-1];
 }
}
struct Work{
 V t,w1,w2,w3,u1,u2,u3,v1;
 Work():t(L),w1(L),w2(L),w3(L),u1(L),u2(L),u3(L),v1(L){}
 void rhs(const V&A,V&B){
  Z d,v;
  for(int k=0;k<L;k+=n){
   for(int i=k;i<k+n;i++){
    auto &p=g[i];dot(d,&D[(i-k)*n],&A[k]);w1[i]=d*p.fac;w1[i].mid();t[i]=A[i]*p.v;t[i].mid();
   }
   for(int j=1;j<=2;j++){
    V &from=j==1?w1:w2,&to=j==1?w2:w3;
    for(int i=k;i<k+n;i++){
     auto &p=g[i];dot(d,&D[(i-k)*n],&from[k]);to[i]=d*(p.fac*p.y)+from[i]*(p.b*R(j+1));to[i].mid();
    }
   }
  }
  // At shared nodes take the inflow trace.
  for(int i=n-1;i<L-1;i+=n){w1[i]=w1[i+1];w2[i]=w2[i+1];w3[i]=w3[i+1];}
  auto &o=g[0]; R ysq=o.y*o.y;
  integral(u1,t,w1[0]*(ysq*R(law)));
  for(int i=0;i<L;i++){auto&p=g[i];B[i]=u1[i]+w1[i]*(p.y*p.y);B[i].mid();t[i]=u1[i]*p.v-A[i]*p.dx;t[i].mid();}
  // At the inner endpoint V=4*wf*y^2*v, V_x=8*wf*y^2*dx.
  integral(u2,t,w2[0]*(ysq*o.y*R(law))+A[0]*(o.v*o.fac*ysq*R(1-law)));
  for(int i=0;i<L;i++){auto&p=g[i];t[i]=u2[i]*p.v-u1[i]*(R(2)*p.dx)+A[i]*p.dxx;t[i].mid();}
  integral(u3,t,w3[0]*(ysq*ysq*R(law))-A[0]*(o.dx*o.fac*ysq*R(1+law)));
  for(int i=0;i<L;i++){
   const Z*J[]={&w3[i],&w2[i],&w1[i],&A[i],&u1[i],&u2[i],&u3[i]};
   auto&p=g[i];t[i]=A[L+i]*p.l;
   for(int j=0;j<24;j++){
    acb_mul(v.a,J[aa[j]]->a,J[bb[j]]->a,prec);
    t[i].madd(v,p.coeff[j]);
   }
   t[i].mid();
  }
  dot(d,D.data(),&A[L]); integral(v1,t,d*(o.fac*ysq*R(law)));
  for(int i=0;i<L;i++){
   int j=(i%n==n-1&&i<L-1)?i+1:i;
   dot(d,&D[(j%n)*n],&A[L+j-j%n]);
   B[L+i]=v1[i]+d*(g[j].fac*g[j].y*g[j].y);B[L+i].mid();
  }
 }
 pair<double,double> observe(const V&A){
  int i=L-1;
  Z x=u1[i],y=u2[i],z=u3[i],p=A[i];
  Z h=v1[i]+(x*x+p*y)*frac(11,60)+(x*y)*frac(1,540)-(x*y*R(3)+p*z)*frac(2,45)-(y*y+x*z)*frac(1,810)+(x*x)*frac(1,180);
  return {x.norm2(),h.norm2()};
 }
};
double maxvalue(const vector<double>&v){
 auto j=max_element(v.begin(),v.end())-v.begin();double y=v.at(j);assert(j>1&&j+2<v.size());
 // five point quartic interpolant, maximizing over the two incident subintervals
 for(int k=-1000;k<=1000;k++){
  double x=k*.001,t=0;
  for(int h=-2;h<=2;h++){double f=v[j+h];for(int l=-2;l<=2;l++)if(l!=h)f*=(x-l)/(h-l);t+=f;} y=max(y,t);
 }
 return sqrt(y);
}
int main(int argc,char**argv){
 auto start=chrono::steady_clock::now();prec=atoi(argv[1]);int power=atoi(argv[2]);law=atoi(argv[3]);assert(law==1||law==-1);
 int dtden=argc>4?atoi(argv[4]):16;int lim=argc>5?atoi(argv[5]):0;
 ifstream in(argc>6?argv[6]:"data/flat.txt"); int count;in>>N>>count;n=N+1;D.resize(n*n);I.resize(n*n);
 for(int i=0;i<n;i++){for(int j=0;j<n;j++)D[n*i+j].read(in);for(int j=0;j<n;j++)I[n*i+j].read(in);}
 for(int j=0;j<24;j++)in>>aa[j]>>bb[j];
 double delay;V A;
 for(int k=0;k<count;k++){
  int key,m;in>>key>>m>>delay;L=n*m;g.resize(L);A.resize(2*L);
  if(key!=power){string skip;getline(in,skip);for(int i=0;i<L;i++)getline(in,skip);continue;}
  for(int i=0;i<L;i++){
   auto&p=g[i]; R x,y;
   for(R*o:{&p.fac,&p.y,&p.b,&p.v,&p.l,&p.dx,&p.dxx,&x,&y})o->read(in);
   acb_set_arb_arb(A[i].a,x.a,y.a); for(auto&c:p.coeff)c.read(in);
  }
  break;
 }
 Work w;V q(2*L),t(2*L),s(2*L);R dt=frac(1,dtden),half=frac(1,2*dtden),sixth=frac(1,6*dtden);
 vector<double>P,H;int steps=lim?lim:int((delay+54)*dtden);
 for(int it=0;it<steps;it++){
  w.rhs(A,q);
  if(it>dtden*(delay-8)){auto obs=w.observe(A);P.push_back(obs.first);H.push_back(obs.second);}
  for(int i=0;i<2*L;i++){s[i]=q[i];t[i]=A[i]+q[i]*half;t[i].mid();}
  for(int j=0;j<2;j++){
   w.rhs(t,q);
   for(int i=0;i<2*L;i++){s[i].madd(q[i],R(2));t[i]=A[i]+q[i]*(j?dt:half);t[i].mid();}
  }
  w.rhs(t,q);
  for(int i=0;i<2*L;i++){A[i].madd(s[i]+q[i],sixth);A[i].mid();}
  if(it%100==0&&(!isfinite(A[L-1].norm2())||A[L-1].norm2()>1.e4)){cerr<<"unstable "<<it<<endl;return 1;}
 }
 cout<<setprecision(14)<<"bits "<<prec<<" eps 1e-"<<power<<" R "<<law<<" nodes "<<L<<" steps "<<steps<<" dt 1/"<<dtden;
 if(!lim){
  double pi=acos(-1.),cn=sqrt(360.)/12*15/(32*pi)*16/3/sqrt(35/(2*pi)),a=maxvalue(P),h=cn*maxvalue(H);
  cout<<" peak22 "<<a<<" peak44 "<<h<<" Rhat "<<hypot(.3736716844180418,.0889623156889357)*h/(2*a*a);
 }
 cout<<" elapsed "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
}
