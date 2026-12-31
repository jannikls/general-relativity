#include "hermite.hpp"
A box(A a,A b,int k,int n){return hull(a+(b-a)*k/n,a+(b-a)*(k+1)/n);}
A bd(Z h,Z t,Z b,A d,int n){
 A U=12,du=(U+d)/n,total=(sq(d)-sq(U))/2-pi()*t.re()/4;
 Z v=Z(1,1)/sqrt(A(2));
 for(int j:{twice,-twice}){ A s=ratio(j,2);
 Z B=b+h*(t-I*s)/2,C0=-I*t/2-3*s/2,C2=-I*(t*t+1-sq(s)+2*I*s*t)/4;
 A b0=1/(1-ab(h)/U),M=up(ab(C0)+b0*ab(B)/U+sq(b0)*ab(C2)/sq(U));
 total=total+b0*ab(B)/U+sq(b0)*ab(C2)/(2*sq(U))+d*M/U+(sq(sq(d)/4+M)+ratio(1,4))/(2*sq(U));
 A a=3;
 for(int k=0;k<n;k++){
 A u=du*(k+1)-d,l=(k==n-1)?U/2:sqrt(sq(u)/4+5);
 Z z(hull(u-du,u),d),w=z*v-h;
 A f=hull(a,l);
 Z V=z*z/4+C0+(C2/w-I*B)/w;
 total=total+du*up(sqrt(sq(up(ab(sq(f)+V)))+sq(up(ab((l-a)/du))))/(2*f));a=l;
 }
 h=conj(h);t=conj(t);b=conj(b);
 }
 return up(total);
}
void estimates(){
 A gap=10;
 for(int j=-155;j<-95;j++){
  A z=ratio(j,100),b=z+ratio(1,100);
  Mat m=matrix(z,70,false),l=matrix(b,70,true);
  A high=dy(approximate(m,0)+.01),low=dy(approximate(l,1)-.01);
  check(inertia(m,high)==1&&inertia(l,low)==1,"index");
  check(high<ratio(24,10),"ground");
  gap=-hi(-gap,high-low);
 }
 printf("gap ");gap.print();puts("");check(ratio(32,10)<gap,"gap");
 A w0=-100;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<4;k++){
   Z h(box(1,3,i,4),hull(-1,1)),t(box(-4,1,j,4),hull(-2,2)),b(box(-7,6,k,4),hull(-2,2));
   w0=hi(w0,bd(h,t,b,3,200));
 }
 printf("logW ");w0.print();puts("");check(w0<60,"logW");
}
struct Node {A x,w;};
vector<Node> panel(int n,A a,A b){
 vector<Node> grid;
 for(int i=0;i<n;i++){
  A x,w0;arb_hypgeom_legendre_p_ui_root(x.a,w0.a,n,i,prec);
  grid.push_back({(a+b+(b-a)*x)/2,(b-a)*w0/2});
 }
 return grid;
}
constexpr int K=74;
struct Record{std::array<A,K> c;A tail;};
Record integrate(Node a0,const vector<Node>&Y){
 A a=a0.x;
 Level z=eigen(a,0,144);
 std::array<A,5> V={sq(a)-z.e,2*twice,-2*a,0,1};
 std::array<A,2*K> w;
 w[0]=sq(z.u);w[1]=2*z.u*z.du;w[2]=sq(z.du)+V[0]*w[0];
 for(int n=3;n<2*K;n++){
   for(int k=0;k<=4&&k+2<=n;k++)w[n]=w[n]+(4*n-8-2*k)*V[k]*w[n-2-k];
   w[n]=w[n]/(n*(n-1)*(n-2));
 }
 A last=0;
 for(int i=2*K-6;i<2*K;i++)last=hi(last,ab(w[i]));
 Record rv;
 for(auto y0:Y){
  A y=y0.x,h=pow(y,3),t=a*sq(y)+sq(h)/4,b=z.e*y/2;
  A D=radial(b,t,h,12),u=3*y0.w*a0.w*pow(y,9)*D/sq(pi());
  check(arb_is_finite(u.a),"finite");
  rv.tail=rv.tail+ab(u)*last;
  A r=sq(sq(y)/2);check(r<1,"series argument");
  for(int n=0;n<K;n++){rv.c[n]=rv.c[n]+u;u=u*r;}
 }
 for(int n=0;n<K;n++)rv.c[n]=rv.c[n]*w[2*n];
 return rv;
}
void run(int nt){
 estimates();
 auto X=panel(96,-ratio(3,2),-1),Y=panel(96,ratio(11,10),ratio(27,20));
 A extra=4*pow(A(10),7)*exp(A(60))*(pow(ratio(7,4),-191)*4/3+pow(A(2),-191)*exp(A(24)));
 printf("external ");extra.print();puts("");check(extra<pow(A(10),-9),"budget");
 vector<Record> out(X.size());
 std::atomic<int> next(0);
 auto work=[&](){for(;;){int i=next++;if(i>=(int)X.size())break;out[i]=integrate(X[i],Y);}flint_cleanup();};
 vector<std::thread> v;for(int k=1;k<nt;k++)v.emplace_back(work);work();for(auto&th:v)th.join();
 Record total;
 for(auto&r:out){for(int i=0;i<K;i++)total.c[i]=total.c[i]+r.c[i];total.tail=total.tail+r.tail;}
 A low=100,high=-100;
 auto eval=[&](A x){A w=0;for(int i=K-1;i>=0;i--)w=w*x+total.c[i];return err(w,total.tail+extra);};
 for(int i=0;i<512;i++){
  A v=eval(box(0,1,i,512));low=-hi(-low,-v);high=hi(high,v);
 }
 printf("rank0 j=%d zero ",twice);eval(0).print(16);printf(" half ");eval(1).print(16);printf(" range ");low.print(16);printf(" ");high.print(16);printf(" tail ");total.tail.print(6);puts("");
}
int main(int argc,char**argv){
 prec=atoi(argv[1]);int nt=atoi(argv[2]);
 setbuf(stdout,nullptr);printf("FLINT %s bits %ld workers %d\n",FLINT_VERSION,prec,nt);
 for(int j:{1,2,4}){twice=j;printf("SPIN2 %d\n",j);run(nt);}
}
