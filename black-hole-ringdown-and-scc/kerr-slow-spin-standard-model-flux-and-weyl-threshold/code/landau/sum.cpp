#include "budget.hpp"
#include "radial.hpp"
using namespace std;
struct Node { A x,w; };
vector<Node> grid[2];
void panel(int g,int n,A a,A b){
 for(int i=0;i<n;i++){
  A x,w;arb_hypgeom_legendre_p_ui_root(x.a,w.a,n,i,prec);
  grid[g].push_back({(a+b+(b-a)*x)/2,(b-a)*w/2});
 }
}
A thermal(int j){
 A z;arb_zeta_ui(z.a,3,prec);
 return -z/(8*pow(pi(),5))*(j%2?A(3)/4:A(1));
}
// Positive, negative and zero spin all use the same normalized solution of spin -j/2.
A kernel(int j,A t,A l){
 int R=l.val()<20?15:l.val()<75?16:l.val()<140?17:l.val()<196?18:19;
 A d=j==0?t*t:j==1?t*l:j==2?sq(l)-t:((sq(l)-t)*(sq(l)-9*t)+9)/(1+sq(t));
 return d*sq(ab(coeff(-j,t,l,R)))-t/(exp(2*pi()*t)-(j%2?-1:1));
}
struct Job {int k; A p,output;};
void integrate(int j,Job&job){
 int k=job.k;bool high=k==1000;
 if(!high && j>0 && j<4 && abs(k)<j){job.output=thermal(j);return;}
 A b=high?235*sqrt(job.p)/160:k>=40?A(235)/k:A(6);
 A a=high?A(235):k*b;
 A sum=0;
 for(const auto&z:grid[high?0:1]){
   A x=b*z.x,t=sq(x),l=a*z.x;
   sum=sum+z.w*pow(z.x,3)*kernel(j,t,l);
 }
 job.output=pow(high?A(235):b,4)*sum/sq(pi());
 check(arb_is_finite(job.output.a),"finite integral");
}
// Weights for the functional sum_{k=160+parity, step 2} T_l(2(160/k)^2-1)/k^4.
// Direct near the lower endpoint, then use the exact finite monomial expansion.
vector<A> weights(int parity){
 vector<A> w(P),mom(P);
 for(int k=160+parity;k<4096;k+=2){
  A x=2*sq(A(160)/k)-1,a=1/pow(A(k),4),b=a*x;
  A error=0;
  auto snap=[&](A t){A r,m;arb_get_rad_arb(r.a,t.a);arb_get_mid_arb(m.a,t.a);error=error+P*r;return m;};
  a=snap(a);b=snap(b);
  for(int l=0;l<P;l++){w[l]=w[l]+err(a,error);A u=snap(2*x*b-a);a=b;b=u;}
 }
 A check0;
 for(int d=0;d<P;d++){
  int n=4+2*d;
  A s=n,p=A(4096+parity)/2,z;
  A factor=pow(A(80),2*d)/16;
  arb_hurwitz_zeta(z.a,s.a,p.a,prec);
  // Independent Euler-Maclaurin enclosure through B48.
  A lead=pow(p,-n), em=lead*(p/(n-1)+A(1)/2);
  A prod=lead*n/(2*p),last;
  for(int r=1;r<=24;r++){
   A b;arb_bernoulli_ui(b.a,2*r,prec);
   last=prod*b;
   em=em+last;
   prod=prod*(n+2*r-1)*(n+2*r)/((2*r+1)*(2*r+2)*sq(p));
  }
  em=err(em,ab(last));
  check(arb_overlaps(em.a,z.a)&&0<em&&0<z,"positive moment overlap");
  mom[d]=factor*em;
  if(d==0)check0=w[0]+mom[d];
 }
 for(int l=0;l<P;l++){
  A c=l%2?-1:1;
  for(int d=0;d<=l;d++){
   w[l]=w[l]+c*mom[d];
   c=c*2*(d-l)*(d+l)/((d+1)*(2*d+1));
  }
  if(!(ab(w[l])<1/pow(A(10),6))){printf("bad weight %d ",l);w[l].print();puts("");abort();}
 }
 A full,base=A(160+parity)/2;
 arb_hurwitz_zeta(full.a,A(4).a,base.a,prec);
 full=full/16;
 check(arb_overlaps(w[0].a,full.a)&&arb_overlaps(w[0].a,check0.a)&&0<mom[0],"full tower mass");
 printf("tower %d EM and Hurwitz agree 248 mass ",parity);w[0].print(42);
 printf(" above4095 ");mom[0].print(42);puts("");
 return w;
}
void run(int j,int nth,const vector<A>& w){
 vector<Job> jobs;
 for(int k=1-j;k<160;k+=2)jobs.push_back({k,0,0});
 int start=jobs.size();
 for(int h=0;h<P;h++){
  A c;arb_cos_pi(c.a,(A(2*h+1)/(2*P)).a,prec);
  jobs.push_back({1000,(1+c)/2,0});
 }
 atomic<int> next{0};
 auto worker=[&](){
  for(;;){int k=next++;if(k>=(int)jobs.size())break;
   integrate(j,jobs[k]);
   if(k%50==0)printf("progress j=%d task=%d\n",j,k);
  }
  flint_cleanup();
 };
 vector<thread> v;
 for(int k=1;k<nth;k++)v.emplace_back(worker);
 worker();for(auto&th:v)th.join();
 A low=0;
 for(int i=0;i<start;i++){
   int k=jobs[i].k,m=(j&&k>=1+j)?2:1;
   printf("level %d %d %d ",j,k,m);jobs[i].output.print(35);puts("");
   low=low+m*jobs[i].output;
 }
 A tail=0;
 for(int i=0;i<P;i++){
   A y=jobs[start+i].output, dot=0;
   printf("sample %d %d ",j,i);y.print(35);puts("");
   // Evaluate the quadrature weight, keeping nodal uncertainty separate.
   for(int l=0;l<P;l++){
    A c;arb_cos_pi(c.a,(A((2*i+1)*l)/(2*P)).a,prec);
    dot=dot+(l?2:1)*c*w[l];
   }
   tail=tail+dot*y/P;
 }
 tail=tail*(j?2:1);
 printf("aggregate %d low ",j);low.print(38);printf(" high ");tail.print(38);
 printf(" sum ");(low+tail).print(38);printf(" expanded ");err(low+tail,3/pow(A(10),30)).print(38);puts("");
 check(mag_cmp_2exp_si(arb_radref((low+tail).a),-96)<0,"accuracy");
}
int main(int argc,char**argv){
 check(argc>=4,"bits threads [j...]");
 prec=atoi(argv[1]);int nth=atoi(argv[2]);setbuf(stdout,nullptr);
 printf("FLINT %s bits %ld workers %d P %d GL %d %d %d\n",FLINT_VERSION,prec,nth,P,G,G0,G1);
 panel(0,G,0,1);panel(1,G0,0,A(1)/4);panel(1,G1,A(1)/4,1);
 auto even=weights(0),odd=weights(1);
 for(int i=3;i<argc;i++){int j=atoi(argv[i]);run(j,nth,j%2?even:odd);}
}
