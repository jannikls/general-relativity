#include "radial.hpp"
constexpr int P=150;
struct Node { A x,w; };
std::vector<Node> grid[2];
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
struct Job {int j,k,h; A p,output;};
void integrate(Job&job){
 int j=job.j,k=job.k;bool high=job.h>=0;
 if(!high && j>0 && j<4 && abs(k)<j){job.output=thermal(j);return;}
 A b=high?216*sqrt(job.p)/128:k>=44?A(216)/k:A(5);
 A a=high?A(216):k*b;
 A sum=0;
 for(const auto&z:grid[high?0:1]){
   A x=b*z.x,t=sq(x),l=a*z.x;
   int R=l.val()<25?12:l.val()<80?13:l.val()<115?14:l.val()<165?15:16;
   A n=number(j,t,l,R);
   A value=t*(n-1/(exp(2*pi()*t)-(j%2?-1:1)));
   sum=sum+z.w*pow(z.x,3)*value;
 }
 job.output=pow(high?A(216):b,4)*sum/sq(pi());
 check(arb_is_finite(job.output.a),"finite integral");
}
void run(int j,int nth){
 std::vector<Job> jobs;
 for(int k=1-j;k<128;k+=2)jobs.push_back({j,k,-1,0,0});
 int start=jobs.size();
 for(int h=0;h<P;h++){
  A c;arb_cos_pi(c.a,(A(2*h+1)/(2*P)).a,prec);
  jobs.push_back({j,0,h,(1+c)/2,0});
 }
 std::atomic<int> next{0};
 auto worker=[&](){
  for(;;){int k=next++;if(k>=(int)jobs.size())break;
   integrate(jobs[k]);
   if(k%50==0){printf("progress j=%d task=%d\n",j,k);fflush(stdout);}
  }
  flint_cleanup();
 };
 std::vector<std::thread> v;
 for(int k=1;k<nth;k++)v.emplace_back(worker);
 worker();for(auto&th:v)th.join();
 A low=0;
 for(int i=0;i<start;i++){
   int k=jobs[i].k,m=(j&&k>=1+j)?2:1;
   printf("level %d %d %d ",j,k,m);jobs[i].output.print(20);puts("");
   low=low+m*jobs[i].output;
 }
 // Interpolate the scaled integral in p=128^2/k^2 on first-kind roots.
 std::array<A,P> c;
 for(int i=0;i<P;i++){
   A x=2*jobs[start+i].p-1,y=jobs[start+i].output;
   printf("sample %d %d ",j,i);y.print(20);puts("");
   A a=1,b=x;
   for(int l=0;l<P;l++){
    c[l]=c[l]+(l?2:1)*a*y/P;
    A w=2*x*b-a;a=b;b=w;
   }
 }
 A norm=0,tail=0;for(auto&r:c)norm=norm+ab(r);
 int end=32768;
 for(int k=128+(j%2?0:1);k<=end;k+=2){
   A x=2*sq(A(128)/k)-1,u=1,vv=x,q=0;
   for(int l=0;l<P;l++){q=q+c[l]*u;A tmp=2*x*vv-u;u=vv;vv=tmp;}
   tail=tail+q/pow(A(k),4);
 }
 tail=err(tail,norm/(3*pow(A(end),3)))*(j?2:1);
 printf("aggregate j=%d low ",j);low.print(22);printf(" polynomial_norm ");norm.print(14);printf(" high ");tail.print(22);
 printf(" sum ");(low+tail).print(22);puts("");fflush(stdout);
}
int main(int argc,char**argv){
 check(argc>=3,"bits threads [j...]");
 prec=atoi(argv[1]);int nth=atoi(argv[2]);
 printf("FLINT %s bits %ld workers %d P %d\n",FLINT_VERSION,prec,nth,P);
 panel(0,218,0,1);panel(1,110,0,A(1)/4);panel(1,232,A(1)/4,1);
 for(int i=3;i<argc;i++)run(atoi(argv[i]),nth);
}
