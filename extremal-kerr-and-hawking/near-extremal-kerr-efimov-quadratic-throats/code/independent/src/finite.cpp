#include "real.hpp"
#include <flint/arb_hypgeom.h>
// Local second derivatives. Each nonlinear vertex contributes its pulled-back
// Hessian weighted by its reverse derivative. All quantities are balls.
struct Vertex{
 R value,adj;
 int a=-1,b=-1;
 R da,db,dd;
 map<int,R> jac;
};
vector<Vertex> net;
void mac(R& x,const R& a,const R& b){arb_addmul(x.a,a.a,b.a,prec);}
struct X{
 int i=-1;
 X()=default;
 X(R x,int key=-1){
  if(key<0&&arb_is_zero(x.a))return;
  i=net.size();net.emplace_back();net[i].value=x;
  if(key>=0)net[i].jac[key]=1;
 }
 R val()const{return i<0?R(0):net[i].value;}
};
X link(X a,X b,R y,R ya,R yb,R yab){
 X x;x.i=net.size();net.emplace_back();auto& r=net.back();
 r.value=y;r.a=a.i;r.b=b.i;r.da=ya;r.db=yb;r.dd=yab;
 for(int k:{0,1}){
  int idx=k?r.b:r.a;
  if(idx>=0)for(auto& it:net[idx].jac)mac(r.jac[it.first],k?yb:ya,it.second);
 }
 return x;
}
X operator+(X a,X b){
 if(a.i<0)return b;
 if(b.i<0)return a;
 return link(a,b,a.val()+b.val(),1,1,0);
}
X operator-(X a,X b){if(b.i<0)return a;return link(a,b,a.val()-b.val(),1,-1,0);}
X operator*(X a,X b){if(a.i<0||b.i<0)return {};return link(a,b,a.val()*b.val(),b.val(),a.val(),1);}
X scale(R c,X a){
 if(a.i<0||arb_is_zero(c.a))return {};
 return link(a,{},a.val()*c,c,0,0);
}
X reciprocal(X a){R v=1/a.val();return link(a,{},v,0-sq(v),0,2*v*sq(v));}
X vol(X a){R v=sqrt(a.val());return link(a,{},v,1/(2*v),0,0-1/(4*v*a.val()));}
void local(X output,Matrix& H,V& grad){
 auto& f=net[output.i];f.adj=1;
 for(auto& e:f.jac)grad[e.first]=e.second;
 for(auto i=net.rbegin();i!=net.rend();i++){
  if(arb_is_zero(i->adj.a))continue;
  if(i->a>=0)mac(net[i->a].adj,i->adj,i->da);
  if(i->b>=0)mac(net[i->b].adj,i->adj,i->db);
  if(arb_is_zero(i->dd.a))continue;
  R v=i->adj*i->dd;
  for(auto& a:net[i->a].jac){
   R w=a.second*v;
   for(auto& b:net[i->b<0?i->a:i->b].jac){
    arb_addmul(H.cell(a.first,b.first),w.a,b.second.a,prec);
    if(i->b>=0)arb_addmul(H.cell(b.first,a.first),w.a,b.second.a,prec);
   }
  }
 }
}
struct Jet{X y,d,h;};
Jet operator+(Jet a,Jet b){return {a.y+b.y,a.d+b.d,a.h+b.h};}
Jet operator*(Jet a,Jet b){return {a.y*b.y,a.d*b.y+a.y*b.d,a.h*b.y+scale(2,a.d*b.d)+a.y*b.h};}
Jet times(X c,Jet a){return {c*a.y,c*a.d,c*a.h};}
Jet inverse(Jet a){X v=reciprocal(a.y);return {v,X{}-v*v*a.d,v*v*(scale(2,v*a.d*a.d)-a.h)};}
using Tensor=array<array<X,4>,4>;
const int ix[]={0,1,2,3};
X density(R x,const V& params,R mass,R gauge,bool perturb){
 net.clear();
 Jet p{X(1-sq(x)),X(0-2*x),X(R(-2))};
 auto profile=[&](int i){
  int k=3*i;
  if(perturb)return Jet{X(params[k]),X(params[k+1]),X(params[k+2])};
  return Jet{X(params[k],k),X(params[k+1],k+1),X(params[k+2],k+2)};
 };
 Jet A=profile(0),pg=p*profile(1),pb=p*profile(2);
 X w(params[9],perturb?-1:9),k(params[10],perturb?-1:10),e(params[11],perturb?-1:11);
 // coordinate order t,phi,R,x. Perturbations carry an extra exp(-R/2).
 Jet base[]={times(k*k,pg)+times(X(R(-1)),A),times(k,pg),pg,A,{},times(w*w,inverse(pg)),times(k,pb),pb};
 base[6].y=base[6].y+e;
 Jet delta[8];
 if(perturb){
  for(int j=0;j<8;j++)delta[j]={X(0,3*j),X(0,3*j+1),X(0,3*j+2)};
  delta[5]=delta[5]+delta[2]*inverse(p);
  for(int j:{1,2,7})delta[j]=delta[j]*p;
 }
 const int a1[]={0,0,1,2,2,3,0,1},a2[]={0,1,1,2,3,3,0,1},power[]={2,1,0,0,0,0,1,0};
 Tensor g,u,dg[4],dd[4][4],h,dh[4],dA;
 for(int l=0;l<8;l++){
  int i=a1[l],j=a2[l];R a=power[l],b=a-frac(1,2);
  Jet z=base[l]+delta[l];
  X v=scale(a,base[l].y)+scale(b,delta[l].y);
  if(l>=6){dA[2][i]=v;dA[3][i]=z.d;continue;}
  auto put=[&](Tensor& M,X y){M[i][j]=M[j][i]=y;};
  put(g,z.y);put(dg[2],v);put(dg[3],z.d);
  put(dd[2][2],scale(sq(a),base[l].y)+scale(sq(b),delta[l].y));
  put(dd[2][3],scale(a,base[l].d)+scale(b,delta[l].d));
  put(dd[3][2],dd[2][3][i][j]);put(dd[3][3],z.h);
  put(h,delta[l].y);put(dh[2],scale(b,delta[l].y));put(dh[3],delta[l].d);
 }
 X det[2];
 for(int i:{0,2}){
  int j=i+1;
  X t=g[i][i]*g[j][j]-g[i][j]*g[j][i];det[i/2]=t;
  X r=reciprocal(t);
  u[i][i]=r*g[j][j];u[j][j]=r*g[i][i];u[i][j]=u[j][i]=scale(-1,r*g[i][j]);
 }
 Tensor G[4],L[4],ric,mixed,em;
 X tr[4];
 for(int a:ix)for(int b:ix)for(int i:ix)for(int j:ix)
  L[a][i][j]=L[a][i][j]+u[i][b]*dg[a][b][j];
 for(int a:ix)for(int i:ix)tr[a]=tr[a]+scale(frac(1,2),L[a][i][i]);
 for(int a:ix)for(int i:ix)for(int j=i;j<4;j++){
  X r;
  for(int b:ix)r=r+u[a][b]*(dg[i][b][j]+dg[j][b][i]-dg[b][i][j]);
  G[a][i][j]=G[a][j][i]=scale(frac(1,2),r);
 }
 // Differentiate the raised Christoffel symbol, using d(g^-1)=-g^-1 dg g^-1.
 for(int i:ix)for(int j=i;j<4;j++){
  if(i/2!=j/2)continue;
  X r;
  for(int a:ix){
   r=r+tr[a]*G[a][i][j];
   for(int b:ix){
    X v=dd[a][i][b][j]+dd[a][j][b][i]-dd[a][b][i][j]-dd[i][j][a][b];
    r=r+scale(frac(1,2),u[a][b]*v+L[i][a][b]*L[j][b][a])-L[a][a][b]*G[b][i][j]-G[a][i][b]*G[b][a][j];
   }
  }
  ric[i][j]=ric[j][i]=r;
 }
 for(int i:ix)for(int j:ix)for(int b:ix){
  mixed[i][j]=mixed[i][j]+u[i][b]*ric[b][j];
  em[i][j]=em[i][j]+u[i][b]*(dA[b][j]-dA[j][b]);
 }
 X scalar,squares,negF,gf;
 for(int i:ix){
  scalar=scalar+mixed[i][i];
  for(int j:ix){squares=squares+mixed[i][j]*mixed[j][i];negF=negF+em[i][j]*em[j][i];}
 }
 // Contracted variation of the connection gives the de Donder functional.
 if(perturb)for(int a:{2,3}){
  X ca;
  for(int i:ix)for(int j:ix){
   X y=dh[i][a][j]-scale(frac(1,2),dh[a][i][j]);
   for(int b:ix)y=y-h[a][b]*G[b][i][j];
   ca=ca+u[i][j]*y;
  }
  gf=gf+u[a][a]*ca*ca;
 }
 return vol(scale(-1,det[0]*det[1]))*(scalar+negF-scale(1/sq(mass),squares-scale(frac(1,3),scalar*scalar))-scale(gauge/2,gf));
}
struct Quadrature{
 R x,w;vector<array<R,3>> P;
 Quadrature(int q,int i,int n):P(2*n+1){
  arb_hypgeom_legendre_p_ui_root(x.a,w.a,2*q,i,prec);w=2*w;
  for(int j=0;j<=2*n;j++){
   arb_hypgeom_legendre_p_ui(P[j][0].a,nullptr,j,x.a,prec);
   for(int k=1;k<=2;k++)if(j)P[j][k]=(2*j-1)*P[j-1][k-1]+(j>=2?P[j-2][k]:R(0));
  }
 }
};
R norm_inf(Matrix& m){
 R z;mag_t t;mag_init(t);arb_mat_bound_inf_norm(t,m.mat);arf_set_mag(arb_midref(z.a),t);mag_clear(t);return z;
}
struct Spectral{
 int n,m,d;
 R eta;
 vector<Quadrature> nodes;
 V seed;
 Spectral(int n,int m,int q,int g):n(n),m(m),d(3*n+4),eta(frac(g,10)),seed(d){
  for(int i=0;i<q;i++)nodes.emplace_back(q,i,n);
  ifstream f("guess.txt");
  for(int i=0;i<46;i++){string a;check(bool(f>>a),"initial data");seed[i/14*n+i%14]=R(a);}
 }
 void assemble(const V& b,R spin,R mu,bool pert,Matrix& H,Matrix& grad){
  int size=pert?8*m:d-1,k=pert?24:12;
  for(auto& nd:nodes){
   V par(12);
   for(int j=0;j<3;j++){
    par[9+j]=b[3*n+j];
    for(int u=0;u<n;u++)for(int l=0;l<3;l++)mac(par[3*j+l],b[n*j+u],nd.P[2*u][l]);
   }
   V g(k);Matrix h(k,k);
   X y=density(nd.x,par,mu,eta,pert);
   local(y,h,g);
   // Columns of the jet map in the Legendre basis.
   vector<vector<pair<int,R>>> jet(size);
   for(int i=0;i<size;i++){
    if(!pert&&i>=3*n){jet[i].emplace_back(9+i-3*n,1);continue;}
    int l=pert?m:n,u=i/l,j=2*(i%l)+(pert&&u==4);
    for(int a=0;a<3;a++)jet[i].emplace_back(3*u+a,nd.P[j][a]);
   }
   for(int j=0;j<size;j++){
    V s(k);
    for(auto& z:jet[j]){
     R w=z.second*nd.w;
     if(!pert)arb_addmul(grad.cell(j,0),w.a,g[z.first].a,prec);
     for(int i=0;i<k;i++)arb_addmul(s[i].a,w.a,h.cell(i,z.first),prec);
    }
    for(int i=0;i<=j;i++)for(auto& z:jet[i])arb_addmul(H.cell(i,j),s[z.first].a,z.second.a,prec);
   }
  }
  if(!pert){
   grad.inc(3*n+1,0,0-8*spin);grad.inc(3*n+2,0,0-8*sqrt(1-sq(spin)));
   for(int i=n;i<2*n;i++){H.put(i,d-1,-1);grad.inc(i,0,0-b.back());grad.inc(d-1,0,0-b[i]);}
   H.put(3*n,d-1,1);grad.inc(3*n,0,b.back());grad.inc(d-1,0,b[3*n]);
   size++;
  }
  for(int i=0;i<size;i++)for(int j=0;j<i;j++)arb_set(H.cell(i,j),H.cell(j,i));
 }
 V iterate(V v,R s,R mu,int count){
  for(int k=0;k<count;k++){
   Matrix H(d,d),F(d,1),step(d,1);
   assemble(v,s,mu,false,H,F);
   check(arb_mat_approx_solve(step.mat,H.mat,F.mat,prec),"Newton");
   for(int i=0;i<d;i++)v[i]=center(v[i]-step.get(i,0));
  }
  return v;
 }
 R probe(V v,R spin,R mu,R r,int id){
  Matrix H(d,d),F(d,1),C(d,d),J(d,d),G(d,1),CF(d,1),CJ(d,d);
  assemble(v,spin,mu,false,H,F);
  check(arb_mat_approx_inv(C.mat,H.mat,prec),"background inverse");
  for(auto& e:v)e=grow(e,r);
  assemble(v,spin,mu,false,J,G);
  arb_mat_mul(CF.mat,C.mat,F.mat,prec);arb_mat_mul(CJ.mat,C.mat,J.mat,prec);
  for(int i=0;i<d;i++)CJ.inc(i,i,-1);
  R ratio=norm_inf(CJ)+norm_inf(CF)/r;
  check(ratio<1,"inclusion "+ratio.str());
  int N=8*m;
  Matrix K(N,N),skip(1,1),D(N-1,N-1),rhs(N-1,1),u(N-1,1);
  assemble(v,spin,mu,true,K,skip);
  for(int i=1;i<N;i++){
   rhs.put(i-1,0,K.get(i,0));
   for(int j=1;j<N;j++)D.put(i-1,j-1,K.get(i,j));
  }
  check(arb_mat_solve(u.mat,D.mat,rhs.mat,prec),"complement");
  R q=K.get(0,0);
  for(int i=1;i<N;i++)q=q-K.get(0,i)*u.get(i-1,0);
  cout<<"SCHUR "<<n<<" "<<m<<" "<<id<<" "<<ratio.str(8)<<" "<<q.str(28)<<endl;
  return q;
 }
 void run(){
  R s("0.01951969366738631914475483742"),mu("1.03370800916977391019490579"),step("1e-28"),r(prec==256?"1e-58":"1e-100"),box("2e-25");
  V x=iterate(seed,s,mu,prec==256?5:6);
  for(int i:{-1,1}){
   V v=iterate(x,s+i*step,mu,prec==256?2:3);
   for(int j=0;j<d;j++)check(sup(v[j]-x[j])+r<box,"nest");
   R y=probe(v,s+i*step,mu,r,i);
   check(y.sign()==(n==30?-1:-i),"endpoint");
  }
  if(n>30){
   check(!probe(x,grow(s,step),mu,box,0).sign(),"uniform box");
   for(int i:{-1,1}){
    R u=mu+i*R("1e-14");
    V v=iterate(x,s,u,prec==256?3:4);
    check(probe(v,s,u,r,2*i)>0,"mass probe");
   }
  }
 }
};
int main(int argc,char**argv){
 try{
  prec=stoi(argv[1]);flint_set_num_threads(1);net.reserve(6000);
  cout<<"FLINT "<<flint_version<<endl;
  Spectral(30,18,42,5).run();
  Spectral(42,27,60,5).run();
  Spectral(50,34,74,8).run();
  cout<<"DONE"<<endl;
 }catch(exception&x){cerr<<"FAIL "<<x.what()<<endl;return 1;}
 net.clear();flint_cleanup();
}
