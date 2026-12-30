#include "ad.hpp"
#include "geometry.hpp"
#include <ctime>
struct Matrix{
 arb_mat_t x;
 Matrix(int n,int m){arb_mat_init(x,n,m);}
 ~Matrix(){arb_mat_clear(x);}
 Matrix(const Matrix&)=delete;
 arb_ptr at(int i,int j){return arb_mat_entry(x,i,j);}
 void add(int i,int j,const B&a){arb_add(at(i,j),at(i,j),a.x,bits);}
 B val(int i,int j=0){B v;arb_set(v.x,at(i,j));return v;}
};
struct NodeQ{
 B y,w;
 vector<array<B,3>> P;
 NodeQ(int i,int n,int Q):P(2*n+1){
  arb_hypgeom_legendre_p_ui_root(y.x,w.x,2*Q,i,bits);w=w*2;
  for(int j=0;j<=2*n;j++){
   auto&a=P[j];arb_hypgeom_legendre_p_ui(a[0].x,a[1].x,j,y.x,bits);
   a[2]=(2*y*a[1]-j*(j+1)*a[0])/(1-sq(y));
  }
 }
 Hess get(const V&U,int n,B beta,bool bg,V&grad,B gf){
  tape.clear();Expr a[12],J[8][6],D[8][6];
  for(int l=0;l<12;l++){
   B v;
   if(l<9)for(int j=0;j<n;j++)v=v+U[(l/3)*n+j]*P[2*j][l%3];
   else v=U[3*n+l-9];
   a[l]=Expr(v,bg?l:-1);
  }
  jets(y,a,J);
  if(bg)return derive(lag(J,beta,nullptr,0),12,grad);
  B p=1-sq(y);Expr o[8][3];
  for(int l=0;l<8;l++){
   Expr v=Expr(B(0),3*l);Expr d(0,3*l+1),dd(0,3*l+2);
   if(l==1||l==2||l==7){
    o[l][0]=mul(p,v);o[l][1]=mul(p,d)-mul(2*y,v);o[l][2]=mul(p,dd)-mul(4*y,d)-mul(2,v);
    if(l==2){
     B i=1/p,j=2*y*i*i,k=(2+6*sq(y))*sq(i)*i;
     o[5][0]=mul(i,v);o[5][1]=mul(i,d)+mul(j,v);o[5][2]=mul(i,dd)+mul(2*j,d)+mul(k,v);
    }
   }else{o[l][0]=o[l][0]+v;o[l][1]=o[l][1]+d;o[l][2]=o[l][2]+dd;}
  }
  for(int l=0;l<8;l++){
   D[l][0]=o[l][0];D[l][1]=mul(rat(-1,2),o[l][0]);D[l][2]=o[l][1];
   D[l][3]=mul(rat(1,4),o[l][0]);D[l][4]=mul(rat(-1,2),o[l][1]);D[l][5]=o[l][2];
   for(int j=0;j<6;j++)J[l][j]=J[l][j]+D[l][j];
  }
  return derive(lag(J,beta,D,gf),24,grad);
 }
 void accumulate(Matrix&A,Matrix&r,const V&U,int n,int m,B beta,bool bg,B gf){
  V grad;
  Hess H=get(U,n,beta,bg,grad,gf);
  int d=bg?3*n+3:8*m, size=bg?n:m;
  auto basis=[&](int i,int j){return bg&&i>=3*n?B(1):P[2*(i%size)+(!bg&&i/size==4)][j];};
  auto start=[&](int i){return bg&&i>=3*n?9+i-3*n:3*(i/size);};
  auto cnt=[&](int i){return bg&&i>=3*n?1:3;};
  for(int i=0;i<d;i++){
   int u=start(i);V row(H.size());
   for(int j=0;j<cnt(i);j++){
    B e=basis(i,j)*w;
    if(bg)r.add(i,0,e*grad[u+j]);
    for(int k=0;k<int(H.size());k++)arb_addmul(row[k].x,e.x,H[u+j][k].x,bits);
   }
   for(int l=0;l<=i;l++)for(int k=0;k<cnt(l);k++)
    arb_addmul(A.at(i,l),row[start(l)+k].x,basis(l,k).x,bits);
  }
 }
};
B infnorm(Matrix&A){
 mag_t m;mag_init(m);arb_mat_bound_inf_norm(m,A.x);B z;arf_set_mag(arb_midref(z.x),m);mag_clear(m);return z;
}
struct Problem{
 int n,m,Q,d;
 vector<NodeQ> nodes;
 V init;
 Problem(int n,int m,int Q):n(n),m(m),Q(Q),d(3*n+4),init(d){
  need(n>=14&&n>=m,"basis");
  for(int i=0;i<Q;i++)nodes.emplace_back(i,n,Q);
  ifstream f("guess.txt");
  for(int j=0;j<46;j++){
   string a;need(bool(f>>a),"seed");init[(j/14)*n+j%14]=B(a);
  }
 }
 void assemble(const V&U,B s,B mu,bool bg,Matrix&A,Matrix&r,B gf){
  for(auto&nd:nodes)nd.accumulate(A,r,U,n,m,1/(2*sq(mu)),bg,gf);
  if(bg){
   // gradient constraints divided by the common 1/8
   r.add(d-3,0,-8*s);r.add(d-2,0,-8*sqrt(1-sq(s)));
   for(int j=n;j<=2*n;j++){
    int i=j<2*n?j:d-4;B c=j<2*n?B(-1):B(1);
    A.add(d-1,i,c);r.add(i,0,c*U.back());r.add(d-1,0,c*U[i]);
   }
  }
  for(int i=0;i<arb_mat_nrows(A.x);i++)for(int j=0;j<i;j++)arb_set(A.at(j,i),A.at(i,j));
 }
 V polish(V x,B s,B mu,int its){
  for(int j=0;j<its;j++){
   Matrix H(d,d),r(d,1),y(d,1);assemble(x,s,mu,true,H,r,0);
   need(arb_mat_approx_solve(y.x,H.x,r.x,bits),"Newton");
   for(int i=0;i<d;i++)x[i]=mid(x[i]-y.val(i));
   cerr<<"newton "<<infnorm(r).out(3)<<" "<<infnorm(y).out(3)<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;
  }
  return x;
 }
 B sample(V x,B s,B mu,B gf,B radius){
  Matrix A(d,d),r(d,1),H(d,d),C(d,d),Y(d,1),e(d,1);
  assemble(x,s,mu,true,A,r,0);
  need(arb_mat_approx_inv(C.x,A.x,bits),"inverse");
  arb_mat_mul(Y.x,C.x,r.x,bits);

  V box=x;for(auto&v:box)v=wide(v,radius);
  assemble(box,s,mu,true,H,e,0);
  arb_mat_mul(A.x,C.x,H.x,bits);
  for(int i=0;i<d;i++)A.add(i,i,-1);
  B def=infnorm(A),rem=infnorm(Y);
  cerr<<"test "<<def.out(5)<<" "<<rem.out(5)<<" k,w "<<x[d-3].out(12)<<" "<<x[d-4].out(12)<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;
  need(def+rem/radius<1,"background inclusion");
  int N=8*m;
  Matrix K(N,N),b(N,1),sol(N,1);
  assemble(box,s,mu,false,K,b,gf);
  // bordered matrix with coordinate zero normalized to unity
  for(int i=1;i<N;i++){arb_neg(b.at(i,0),K.at(i,0));arb_zero(K.at(i,0));}
  b.add(0,0,1);B k00=K.val(0);arb_one(K.at(0,0));
  V orig(N);for(int i=1;i<N;i++){orig[i]=K.val(0,i);arb_zero(K.at(0,i));}
  need(arb_mat_solve(sol.x,K.x,b.x,bits),"border solve");
  B g=k00;for(int i=1;i<N;i++)g=g+orig[i]*sol.val(i);
  cout<<"SAMPLE "<<s.out(36)<<" "<<mu.out(36)<<" "<<gf.out(5)<<" "<<def.out(5)<<" "<<rem.out(5)<<" "<<g.out(32)<<endl;
  cerr<<"time "<<double(clock())/CLOCKS_PER_SEC<<endl;
  return g;
 }
};
int main(int argc,char**argv){
 try{
  need(argc==6,"arguments");bits=stoi(argv[1]);flint_set_num_threads(1);tape.reserve(4000);
  int n=stoi(argv[2]),m=stoi(argv[3]),Q=stoi(argv[4]);
  Problem P(n,m,Q);
  B s("0.01951969366738631914475483742"),mu("1.03370800916977391019490579");
  B gf=rat(stoi(argv[5]),10),h("1e-14"),q("1e-28");
  cout<<"CHARGED "<<bits<<" "<<n<<" "<<m<<" "<<Q<<" "<<gf.out(5)<<endl;
  V x=P.polish(P.init,s,mu,bits==256?5:6);
  B fine=bits==256?B("1e-62"):B("1e-108");
  V l=P.polish(x,s-q,mu,bits==256?2:3),r=P.polish(x,s+q,mu,bits==256?2:3);
  B a=P.sample(l,s-q,mu,gf,fine),b=P.sample(r,s+q,mu,gf,fine);
  B box("1e-24");
  for(int i=0;i<P.d;i++)need(magb(l[i]-x[i])+magb(r[i]-x[i])+fine<box,"nesting");
  P.sample(x,wide(s,q),mu,gf,box);
  need(a.sign()*b.sign()==-1,"tip cross");
  B spin=s-q*(a+b)/(b-a);
  B c=P.sample(P.polish(x,s,mu-h,bits==256?3:4),s,mu-h,gf,fine);
  B d=P.sample(P.polish(x,s,mu+h,bits==256?3:4),s,mu+h,gf,fine);
  B g=(d-c)/(2*h),g2=(c+d-a-b)/sq(h);
  cout<<"PARABOLA "<<spin.out(38)<<" "<<(mu-g/g2).out(38)<<" "<<g2.out(10)<<" "<<((b-a)/(2*q)).out(10)<<endl;
  cout<<"DONE"<<endl;
 }catch(exception&e){cerr<<"FAIL "<<e.what()<<endl;return 1;}
 flint_cleanup();return 0;
}
