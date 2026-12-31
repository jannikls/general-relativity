// Standalone FLINT/Arb verifier. Decimal input is read as balls at prec bits.
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb_poly.h>
#include <algorithm>
#include <string>
#include <vector>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <cstdio>
using namespace std;
slong prec;
void check(bool b,const char* s){if(!b){fprintf(stderr,"FAIL %s\n",s);exit(1);}}
struct B{
 arb_t v;
 B(long a=0){arb_init(v);arb_set_si(v,a);}
 B(const B& a){arb_init(v);arb_set(v,a.v);}
 B& operator=(const B& a){arb_set(v,a.v);return *this;}
 ~B(){arb_clear(v);}
};
B readB(istream& f){string s;B r;check(bool(f>>s)&&!arb_set_str(r.v,s.c_str(),prec)&&arb_is_finite(r.v),"read");return r;}
#define OP(sym,n) B operator sym(const B& a,const B& b){B x;arb_##n(x.v,a.v,b.v,prec);return x;}
OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
#define FN(n) B n(const B& a){B x;arb_##n(x.v,a.v,prec);return x;}
FN(exp) FN(log) FN(sqrt) FN(log1p) FN(expm1)
B sq(B a){return a*a;}
B cube(B a){return a*a*a;}
B rt(B x){B t;arb_root_ui(t.v,x.v,3,prec);return t;}
B pi(){B x;arb_const_pi(x.v,prec);return x;}
B fromdbl(double d){B x;arb_set_d(x.v,d);return x;}
double dbl(const B& a){return arf_get_d(arb_midref(a.v),ARF_RND_NEAR);}
bool operator<(const B& a,const B& b){return arb_lt(a.v,b.v);}
void show(const char* label,const B& a){check(arb_is_finite(a.v),label);printf("%s = ",label);arb_printn(a.v,prec==256?54:118,0);puts("");}
B distance(){
 const int R=5;
 vector<int> x,y;
 for(int i=1-R;i<R;i++)for(int j=1-R;j<R;j++)if(i*i+j*j<R*R){x.push_back(i);y.push_back(j);}
 int N=x.size();check(N==69,"disk count");
 arb_mat_t G,L,H;arb_mat_init(G,N,N);arb_mat_init(L,N,N);arb_mat_init(H,N,N);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  B t=sq(x[i]-x[j])+sq(y[i]-y[j]),u=B(25-x[i]*x[i]-y[i]*y[i])*(25-x[j]*x[j]-y[j]*y[j])/25;
  B g=(i==j?u:u-t*log1p(u/t))/(16*pi());
  arb_set(arb_mat_entry(G,i,j),g.v);
 }
 check(arb_mat_cho(L,G,prec),"disk SPD");
 arb_mat_inv_cho_precomp(H,L,prec);
 B d;arb_set(d.v,arb_mat_entry(H,N/2,N/2));d=1/sqrt(d);
 show("disk distance",d);check(B(1756247)/10000000<d,"pivot");
 arb_mat_clear(G);arb_mat_clear(H);arb_mat_clear(L);return d;
}
B entropy(const vector<B>& x,const vector<B>& p){
 int n=x.size();
 acb_mat_t G,R;acb_mat_init(G,n,n);acb_mat_init(R,n,n);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  B g=sqrt(p[i]*p[j])*exp((0-sq(x[i]-x[j]))/2);
  acb_set_arb(acb_mat_entry(G,i,j),g.v);
 }
 acb_ptr a=_acb_vec_init(n),v=_acb_vec_init(n);
 check(acb_mat_approx_eig_qr(a,NULL,R,G,NULL,0,prec),"QR");
 check(acb_mat_eig_simple(v,NULL,NULL,G,a,R,prec),"verified eigenvalues");
 B s,t;
 for(int i=0;i<n;i++){
  B l;arb_set(l.v,acb_realref(v+i));check(arb_contains_zero(acb_imagref(v+i))&&0<l,"positive eig");
  t=t+l;s=s-l*log(l);
 }
 check(arb_contains_si(t.v,1),"unit trace");
 _acb_vec_clear(a,n);_acb_vec_clear(v,n);acb_mat_clear(G);acb_mat_clear(R);return s;
}
B lower(){
 B d=distance(),S,M,J;
 ifstream f("alphabet.txt");int j,n;int last=-20;
 while(f>>j>>n){
  check(j==last+1 && n>=2 && n<=14,"layer");last=j;
  vector<B> x(n),p(n);B norm,m;
  for(int i=0;i<n;i++){
   x[i]=readB(f);p[i]=readB(f);
   check((i?x[i-1]<x[i]:arb_is_zero(x[i].v))&&0<p[i],"positive alphabet");norm=norm+p[i];
  }
  for(int i=0;i<n;i++){p[i]=p[i]/norm;m=m+x[i]*p[i];}
  B density=fromdbl(ldexp(.5,j)),h=1/sqrt(2*density),s=entropy(x,p);
  S=S+s*density;M=M+density*m/(h*d);J=J+density*(1-p[0]);
  printf("level %d states %d H %.12g mean %.12g\n",j,n,dbl(s),dbl(m));
 }
 check(last==8 && f.eof(),"level count");
 show("S density",S);show("M density",M);show("nonzero sites per (S0 L)^(1/3)",J*rt(16/sq(M)));
 check(B(20815318295L)/10000000000L<S && M<B(77561362264L)/10000000000L,"Lean density inputs");
 B C=S*rt(16/sq(M));show("C witness",C);check(B(133862654)/100000000<C,"lower");return C;
}
const int N=60, K=10;
B d[K],u[K][N+1];
int leaves=0;
void verifyPoly(const arb_poly_t f,int a,int b,int depth){
 // Range by expanding around the midpoint of the subinterval.
 B mid=B(a+b)/32768,rad=B(b-a)/32768;
 arb_poly_t g;arb_poly_init(g);arb_poly_taylor_shift(g,f,mid.v,prec);
 B bound,c;
 for(int i=arb_poly_length(g)-1;i>=1;i--){
  arb_poly_get_coeff_arb(c.v,g,i);arb_abs(c.v,c.v);bound=(bound+c)*rad;
 }
 arb_poly_get_coeff_arb(c.v,g,0);arb_poly_clear(g);
 if(bound<c){leaves++;return;}
 if(depth==0){show("poly midpoint",mid);show("poly value",c);show("bound",bound);check(false,"cost polynomial");}
 verifyPoly(f,a,(a+b)/2,depth-1);verifyPoly(f,(a+b)/2,b,depth-1);
}
void dual(){
 ifstream f("basis.txt");
 for(B& a:d){a=readB(f);check(B(3)/2<a&&a<80,"energy");}
 for(int i=1;i<=N;i++)for(int k=0;k<K;k++)u[k][i]=readB(f);
 for(int k=0;k<K;k++){
  for(int j=0;j<k;j++){
   B dot;for(int i=1;i<=N;i++)dot=dot+u[k][i]*u[j][i];
   for(int i=1;i<=N;i++)u[k][i]=u[k][i]-dot*u[j][i];
  }
  B t;for(int i=1;i<=N;i++)t=t+sq(u[k][i]);
  check(B(99)/100<t && t<B(101)/100,"orthonormalization");
  for(int i=1;i<=N;i++)u[k][i]=u[k][i]/sqrt(t);
 }
 B fact[N+1],w[2*N+1],eps=B(1)/100000000;
 fact[0]=1;
 for(int i=0;i<=N;i++){
  if(i)fact[i]=i*fact[i-1];
  w[2*i]=(1-eps)/fact[i];
  if(i)w[2*i-1]=B(-80)/fact[i];
 }
 // z in [0,4], discarded expectation divided by z bounded by a geometric series.
 B rem=1;for(int i=0;i<61;i++)rem=rem*16;
 rem=rem*81/(4*fact[60]*61);
 show("tail cost / z bound",rem*3/2);
 check(rem*3/2<eps,"tail");
 for(int k=0;k<K;k++)for(int i=1;i<=N;i++)for(int j=1;j<=N;j++)
   w[i+j-1]=w[i+j-1]+(80-d[k])*u[k][i]*u[k][j]/sqrt(fact[i]*fact[j]);
 arb_poly_t fpol;arb_poly_init(fpol);
 for(int i=0;i<=2*N;i++)arb_poly_set_coeff_arb(fpol,i,w[i].v);
 verifyPoly(fpol,0,65536,16);arb_poly_clear(fpol);
 printf("cost polynomial certified on [0,4] using %d leaves\n",leaves);
}

B noise(){
 B a=(sqrt(B(2))-1)/2;
 B w=exp((1+a)*log1p(a)-a*log(a));
 check(w<B(174)/100,"bin entropy");return w;
}
double proposal(double m){
 // This need not be optimal. Only the exact binary value of b is used.
 double a=1e-18,b=50;
 for(int k=0;k<95;k++){
  double q=(a+b)/2, z=0,moment=0;
  auto add=[&](double v,double e){z+=v;moment+=v*e;};
  for(B& y:d)add(std::exp(-q*dbl(y)),dbl(y));
  double r=1/(-std::expm1(-q));
  add(50*std::exp(-80*q),80);
  add(std::exp(-81*q)*r,80+r);
  add(1.74*std::exp(-4*q)*r,3+r);
  if(moment>m*(1+z))a=q;else b=q;
 }
 double mid=(a+b)/2;
 int e=0;
 double h=std::frexp(mid,&e);
 return std::ldexp(std::round(h*1048576),e-20);
}
B coeff(){
 B D=8*pi()*144/105,I=B(2)/7;
 return rt(16)*2*D/(16*sq(pi())*I)*rt(sq(2*pi()/(5*sqrt(D))));
}
B upper(){
 dual();B w=noise(),C;
 // integrate each affine majorant exactly against m^(-5/3)/3
 const int n=128;
 B step=B(1)/n,dl=expm1(step/3),dc=(0-expm1((0-2*step)/3))/2;
 for(int j=-48*n;j<30*n;j++){
  B t=exp(B(j)/(3*n)),b=fromdbl(proposal(std::exp((j+.5)/n)));
  check(0<b,"beta");
  B r=1/(0-expm1(0-b)),z=exp(0-80*b)*(49+r)+w*exp(0-4*b)*r;
  for(B& a:d)z=z+exp(0-a*b);
  C=C+b*t*dl+log1p(z)*dc/sq(t);
 }
 // m<exp(-48), beta=log(1/m), log Z <= 100 m.
 // m>exp(30), beta=1/m, Z <= 100 m.
 B small=exp(B(-16))*(48+3+100),large=exp(B(-20))*(1+30+log(B(100))+B(3)/2)/2;
 show("cap coefficient",coeff());show("middle integral",C);show("small tail",small);show("large tail",large);
 check(coeff()<B(137763314792L)/100000000000L && C+small+large<B(44898100711L)/10000000000L,"Lean dual inputs");
 B U=coeff()*(C+small+large);show("C dual",U);return U;
}
int main(int argc,char** argv){
 check(argc==2,"bits");prec=atoi(argv[1]);check(prec==256||prec==512,"precision");
 printf("FLINT %s prec=%ld\n",FLINT_VERSION,prec);
 B L=lower(),U=upper();
 B H=B(618531119)/100000000;
 check(U<B(6185311182L)/1000000000L && U<H,"upper");
 B logS=14*log(B(10)),allowance=168+B(27)/4*logS*(2+3*logS);
 show("remainder ceiling at S=1e14",allowance);
 check(allowance<100000,"finite window");
 B A=4*pi(),db=8*exp(B(3)/2),ep=B(1)/50,delta=B(1)/100000000;
 B t0=rt(sqrt(db/A))/2000,c=(1+ep)/sqrt(1-ep);
 B low=rt(16)*4*sq(rt(db/A))*sq(t0)*((1+log(B(2)))/2+B(3)/4-B(3)/2*log(t0));
 B margin=111*sq(rt(4*delta/sqrt(ep)));
 show("finite grid low modes",low);show("finite grid margin",margin);
 check(low<B(1)/1000 && margin<B(6)/1000 && sq(rt(c))/sqrt(B(99)/100)<B(106)/100,"grid errors");
 show("ratio",U/L);show("inv cube at dual",1/cube(U));
 show("inv cube at decimal endpoint",1/cube(H));
 show("boost at decimal endpoint",cube((B(1103295168)/10000000)/H));
 show("Kerr limit C upper",rt(2)*H);show("Kerr limit inv cube",1/(2*cube(H)));
 B Usg=coeff()*rt(3)*sqrt(B(3))*pi();
 show("signed C upper",Usg);
 check(H/L<B(462064)/100000,"ratio");
 check(B(42258622)/10000000000L<1/cube(H),"purification");
 check(B(5675)<cube((B(1103295168)/10000000)/H),"boost");
 show("photon inverse slope",B(2)/3);
 puts("PASS");return 0;
}
