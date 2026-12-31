// Ball arithmetic for printed/digitized decimal inputs. No floating-point quadrature.
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <algorithm>
#include <atomic>
#include <cassert>
#include <iostream>
#include <fstream>
#include <sstream>
#include <thread>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
long prec;
struct A {
 arb_t v;
 A(long n=0){arb_init(v);arb_set_si(v,n);}
 A(const string &s){arb_init(v);if(arb_set_str(v,s.c_str(),prec))throw runtime_error("parse "+s);}
 A(const A&o){arb_init(v);arb_set(v,o.v);}
 A&operator=(const A&o){arb_set(v,o.v);return *this;}
 ~A(){arb_clear(v);}
 string str(int digits=23)const{char*s=arb_get_str(v,digits,0);string z(s);flint_free(s);return z;}
};
#define BIN(OP,fn) A operator OP(const A&a,const A&b){A r; fn(r.v,a.v,b.v,prec);return r;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
bool operator<(const A&a,const A&b){return arb_lt(a.v,b.v);}
A operator-(const A&a){A r;arb_neg(r.v,a.v);return r;}
A powr(const A&a,int n){A r;arb_pow_ui(r.v,a.v,n,prec);return r;}
A sq(const A&a){return a*a;}
#define FUN(n,f) A n(const A&a){A r;f(r.v,a.v,prec);return r;}
FUN(ex,arb_exp) FUN(rt,arb_sqrt) FUN(ln,arb_log) FUN(sn,arb_sin) FUN(cs,arb_cos) FUN(erfB,arb_hypgeom_erf) FUN(inv,arb_hypgeom_erfinv)
A err(A x,const A&rad){arb_add_error(x.v,rad.v);return x;}
A pi,C,lp,tp,F,Z;
using V=vector<A>;
using Table=vector<V>;
Table choose;
void out(const string&k,const A&v){
 if(!arb_is_finite(v.v))throw runtime_error(k+" nonfinite");
 cout<<k<<"\t"<<v.str()<<"\n";
}
Table load(string name,int skip=-1){
 ifstream f("data/"+name+".txt"); if(!f)throw runtime_error(name);
 Table res;string l;
 while(getline(f,l))if(l.size()&&l[0]!='#'){
  istringstream t(l);string s;V row;int j=0;
  while(t>>s){if(j!=skip)row.emplace_back(s);++j;}res.push_back(row);}
 return res;
}
template<class Fun>void parallel(int n,Fun f){
 vector<thread> pool;atomic<int> i{0};
 for(int h=0;h<3;++h)pool.emplace_back([&](){int j;while((j=i.fetch_add(1))<n)f(j);flint_cleanup();});
 for(auto&t:pool)t.join();
}
V powers(const A&x,int n){V v(n+1);v[0]=1;for(int j=1;j<=n;j++)v[j]=v[j-1]*x;return v;}
V moments(const A&x,const A&scale,int N){
 // integral (scale*r)^n cos[x(1-r)] dr via Euler beta. Taylor remainder bounded by first omitted absolute term.
 V m(2*N+1);A a=1,y=-sq(x);
 for(int n=0;n<=2*N;n++){
  A t=a/(n+1),s;
  for(int j=0;j<N;j++){s=s+t;t=t*y/((n+2*j+2)*(n+2*j+3));}
  m[n]=err(s,t);a=a*scale;
 }
 return m;
}
V shiftmom(const V&m,const A&a){
 V w(m.size()),p=powers(a,int(m.size()));
 for(int i=0;i<int(m.size());i++)for(int j=0;j<=i;j++)w[i]=w[i]+m[j]*p[i-j]*choose[i][j];
 return w;
}
struct Response{A base,shift;};
Response kernel(const A&x,const A&r,int N,bool offset=false){
 // second arm length ratio r. In shifted case r=1, displacement (+a,+a).
 V u=moments(x,1,N),v=moments(x*r,r,N);
 A a=A("0.63")/A("39.06"),q=-3*sq(x);
 V plus,minus,sep(N+1),p=powers(sq(a),N);
 if(offset){plus=shiftmom(u,a);minus=shiftmom(v,-a);}
 A term=1,b,s;
 for(int n=0;n<=N;n++){
  A straight,cross,parallelShift,crossShift;
  for(int k=0;k<=2*n;k++){
   A z=choose[2*n][k]*v[2*n-k];if(k%2)z=-z;
   straight=straight+z*u[k];
   if(offset)sep[n]=sep[n]+z*plus[k];
  }
  for(int k=0;k<=n;k++){
   cross=cross+choose[n][k]*u[2*k]*v[2*n-2*k];
   if(offset){
    parallelShift=parallelShift+choose[n][k]*sep[k]*p[n-k];
    crossShift=crossShift+choose[n][k]*plus[2*k]*minus[2*n-2*k];
   }
  }
  if(n>0){b=b+term*(straight-cross);if(offset)s=s+term*(parallelShift-crossShift);}
  term=term*q/((2*n+2)*(2*n+3));
 }
 // |D|^2 <= 3 for all pairs here, |cos|<=1. Taylor on sin through degree 2N+2.
 assert(0<r && r<A("1.01") && a<A("0.02"));
 A tail=2*term*powr(3,N+1);
 return {err(b,tail),err(s,tail)};
}
A xof(const A&f,const A&L){return 2*pi*f*L/C;}
A ir(const A&x,const A&xi=1){return sq(x)/(sq(xi)+sq(x));}
struct Fit{
 A num,den,chi;
 void add(A y,A sig,A t){A w=A(1)/sq(sig);num=num+w*y*t;den=den+w*sq(t);chi=chi+w*sq(y);}
 void report(string k)const{
  A h=num/den,s=1/rt(den),t=h/s;
  A floor=0;if(0<h)floor=h;else if(!arb_is_nonpositive(h.v))throw runtime_error("ambig sign");
  out(k+".hat",h);out(k+".se",s);out(k+".chi0",chi);out(k+".z1",(1-h)/s);
  out(k+".gauss95",h+Z*s);out(k+".floor95",floor+Z*s);out(k+".floor3",floor+3*s);
  out(k+".flat_prior95",h+s*rt(2)*inv(1-A("0.05")*(1+erfB(t/rt(2)))));
 }
};
Fit longrun[2];
void prl(){
 auto m=load("PRL");assert(m.size()==2343);
 V v(m.size()),x(m.size());A L("39.06");
 parallel(m.size(),[&](int i){
  x[i]=xof(m[i][0]*1000000,L);
  v[i]=F*sq(L)*kernel(x[i],1,58,true).shift;
 });
 for(int j=0;j<2;j++){
  // Whiten adjacent published correlations by a lower bidiagonal Cholesky solve
  A prevx,prevy,prevd=1;Fit diag,corr;
  for(size_t i=0;i<m.size();i++){
   A sx=v[i]*ir(x[i],j)/rt(m[i][2]),sy=m[i][1]/rt(m[i][2]);
   diag.add(sy,1,sx);
   A sub=i && m[i][0]-m[i-1][0]<A("0.005")?A("0.0287")/prevd:A(0);
   prevd=rt(1-sq(sub));prevx=(sx-sub*prevx)/prevd;prevy=(sy-sub*prevy)/prevd;
   corr.add(prevy,1,prevx);
  }
  diag.report("PRL.diag"+to_string(j));corr.report("PRL.corr"+to_string(j));
 }
}
A Phi(A x){return (1+erfB(x/rt(2)))/2;}
A cal95(A h,A se){
 // Posterior with flat nonnegative alpha, mean-one lognormal response g.
 // The normalization tilts the log-response Gaussian by exp(-log g).
 A v=ln((1+sq(A("0.102")))*(1+sq(A("0.103")))),w=rt(v);
 int n=640; V weights(n),g(n+1);A last=Phi(-9);
 for(int i=0;i<=n;i++){
  A z=A(18)*i/n-9;
  g[i]=ex(w*z-3*v/2);
  if(i){A q=Phi(z);weights[i-1]=q-last;last=q;}
 }
 A threshold=1-A("0.05")*Phi(h/se),l=0,r=10*se;
 auto sign=[&](A b){
  A lower,upper=2*Phi(-9),p=Phi((g[0]*b-h)/se);
  for(int i=0;i<n;i++){lower=lower+weights[i]*p;p=Phi((g[i+1]*b-h)/se);upper=upper+weights[i]*p;}
  return upper<threshold?-1:threshold<lower?1:0;
 };
 assert(sign(l)==-1 && sign(r)==1);
 for(int k=0;k<18;k++){
  A mid=(l+r)/2;int c=sign(mid);
  if(c==0){
   A a=mid-A("0.008")*se,b=mid+A("0.008")*se;
   assert(sign(a)==-1 && sign(b)==1);l=a;r=b;break;
  } else if(c<0)l=mid;else r=mid;
 }
 return err((l+r)/2,(r-l)/2);
}

void holo(){
 Table h=load("holo_real"),imag=load("holo_imag");assert(h.size()==75);
 vector<Response> y(h.size());
 parallel(h.size(),[&](int i){y[i]=kernel(xof(h[i][0]*1000000,A("39.06")),1,84,true);});
 for(string xi:{"0","0.3","1","2","3","5","10"}){
  Fit base,shift,im;int n=0;
  for(int i=0;i<75;i++)if(1<h[i][0]){
   ++n;A x=xof(h[i][0]*1000000,A("39.06")),scale=F/tp*ir(x,A(xi));
   base.add(h[i][1],h[i][2],scale*y[i].base);shift.add(h[i][1],h[i][2],scale*y[i].shift);
   im.add(imag[i][1],imag[i][2],scale*y[i].shift);
  }
  assert(n==71);base.report("Holo."+xi);shift.report("HoloShift."+xi);
  if(xi=="0"||xi=="1")longrun[xi=="1"]=shift;
  if(xi=="0"||xi=="1")im.report("HoloImag."+xi);
 }
}
void s5(){
 A conv=3*sq(A(68000)/A("3.0856775814913673e22"))/(10*sq(pi)*powr(900,3));
 A S=A("7.7e-4")*conv,c1=rt(3)*lp*8000000/(4*powr(C,3)),a=460,b=1000;
 out("S5.S95",S);out("S5.f4low",S/c1*(1/powr(a,3)-1/powr(b,3))/3/(1/a-1/b));
 out("S5.worstlow",S/c1/sq(a));
 auto m=load("s5"),bands=load("s5_table");assert(m.size()==1749&&bands.size()==5);
 Table y(m.size(),V(5));
 parallel(m.size(),[&](int i){
  A x=xof(m[i][0],4000),v=F*kernel(x,A("0.5"),16).base;
  y[i]={v,v*ir(x/rt(2)),v*rt(ir(x)*ir(x/2)),v*ir(x/2),v*ir(x)};
 });
 for(int j=0;j<5;j++){
  string k="S5."+to_string(j);
  Fit direct,noise,imag,flat;A bias,absbias;
  for(size_t i=0;i<m.size();i++){
   A t=y[i][j]/conv,s=m[i][3];
   direct.add(m[i][1],s,t);noise.add(m[i][2],s,t);imag.add(m[i][4],s,t);
   flat.add(m[i][1],s,1);
   A e=m[i][2]*t/sq(s);bias=bias+e;A q;arb_abs(q.v,e.v);absbias=absbias+q;
  }
  direct.report(k+".direct");imag.report(k+".imag");noise.report(k+".environment");
  A se=1/rt(direct.den),hat=direct.num/direct.den,aug=rt(sq(se)+sq(bias/direct.den));
  out(k+".sigma_aug",aug);
  out(k+".absolute_PEM_guard",hat+Z*se+absbias/direct.den);
  out(k+".aug_gauss95",hat+Z*aug);
  out(k+".aug95",(0<hat?hat:A(0))+Z*aug);
  if(j<2){
   out(k+".logcal95",cal95(hat,aug));
   Fit joint=longrun[j];joint.add(hat,aug,1);joint.report(k+".joint");
  }
  if(j==0){
   out("S5.flat_est",flat.num/flat.den);out("S5.flat_sigma",1/rt(flat.den));
   A u=0;for(auto&d:m)u=u+d[2]/sq(d[3]);out("S5.flat_env",u/flat.den);
   out("S5.flat_logcal95",cal95(flat.num/flat.den,rt(1/flat.den+sq(u/flat.den))));
  }
  A minY=y[0][j];
  for(size_t i=1;i<m.size();i++)assert(minY<y[i][j]);
  out(k+".worst_available",S/minY);
  A total,W,low,high;Fit fit,stat;int count=0;
  for(auto &d:bands){
   A sum,w;
   for(size_t i=0;i<m.size();i++)if((d[0]<m[i][0]||d[0]<A(461)) && !(d[1]<m[i][0])){
    A wt=1/sq(m[i][3]);sum=sum+wt*y[i][j];w=w+wt;++count;
   }
   A t=sum/w,T=t/(conv*A("1e-4")),bw=1/sq(d[4]);
   stat.add(d[2],d[4],T);fit.add(d[2],rt(sq(d[4])+sq(d[3])),T);
   W=W+bw;total=total+bw*t;
   A x=xof(d[1],4000),z=sq(x)+sq(x/2);
   A eps=z/2*sq(x)/8+2*sq(3*z)/120;
   auto mod=[&](A f){A p=xof(f,4000);return j==0?A(1):j==1?ir(p/rt(2)):j==2?rt(ir(p)*ir(p/2)):j==3?ir(p/2):ir(p);};
   A small=(c1*sq(d[0])-eps*F)*mod(d[0]),large=(c1*sq(d[1])+eps*F)*mod(d[1]);
   assert(0<small && small<t && t<large);
   low=low+bw*small;high=high+bw*large;
   out(k+".template_"+d[0].str(3),T);
  }
  assert(count==1749);
  A num=0;for(size_t i=0;i<m.size();i++)num=num+y[i][j]/sq(m[i][3]);out(k+".project_raw",S*flat.den/num);
  out(k+".published_projection",S*W/total);out(k+".projection_lower",S*W/high);out(k+".projection_upper",S*W/low);
  stat.report(k+".stat");fit.report(k+".PEM");
 }
}
A angular(A theta,A N,int K){
 // N integral hard cutoff. Collapse the l sum in the hypergeometric polynomial.
 A z=sq(sn(theta/2)),s=0,b=1;
 for(int k=1;k<=K;k++){
  A m=N-k,t=1;for(int j=1;j<=2*k;j++)t=t*(m+j)/j;
  // t = binomial(N+k,2k)
  A h=0;
  for(int r=2*k;r>=k+1;r--){
   h=h+t/r;
   t=t*(r-k-1)/(m+r);
  }
  b=b*z*(2*k)*(2*k-1)/(k*k);
  A term=b*h;
  s=(k%2?s+term:s-term);
  if(k==K){
   A ratio=z*(N-k)*(N+k+1)/((k+1)*(k+1));
   assert(ratio<A("0.5"));
   return err(s,2*term*ratio);
  }
 }
 throw runtime_error("K");
}
A I(A U){
 if(170<U){
  assert(170<U);
  A gamma;arb_const_euler(gamma.v,prec);
  return err(ln(U/2)+gamma-1,(6+ln(U))/U);
 }
 A t=1,s;
 for(int j=1;j<=300;j++){
  t=-t*sq(U)/(4*j*j);
  s=s-t/(2*j*(2*j+1));
 }
 assert(U<171);
 return err(s,t);
}
void astro(){
 A ly("9.4607304725808e15");
 auto run=[&](string tag,A D,A B,A budget){
  A pre=D*lp/(8*sq(pi)),theta=B/D;
  auto fun=[&](A f){return I(rt(2)*xof(f,B));};
  out(tag+".prefactor",pre);
  if(tag=="PDS"||tag=="PDS30"){
   for(int width:{20000,25000}){
    for(int freq:{17000000,17600000}){
     out(tag+".narrow"+to_string(freq)+"_"+to_string(width),budget/pre/(fun(freq+width/2)-fun(freq-width/2)));
    }
   }
  }
  if(tag=="PDS"){
   for(string n:{"1e18","1e23","1e24"}){
    A N(n),q=ex(-1/N),d=2*sq(sn(theta/2)),r=1-q;
    // Rationalized integral of the Legendre generating function.
    A cov=ln((2-d)/(rt(sq(r)+2*q*d)+r-d))/q;
    A diff=-ln(r)/q-cov;
    out("PDS.abel"+n,budget/pre/diff);
   }
  }
  for(string f:{"1000","19324","130000","1000000","2000000","8000000","15460000","15600000","17000000","36000000"}){
   out(tag+".f"+f,budget/pre/fun(A(f)));
  }
  for(string arm:{"4000","600","39.06","5","1.83"}){
   A f=A("1.62")*C/(2*pi*A(arm));
   out(tag+".x162_L"+arm,budget/pre/fun(f));
  }
  out(tag+".1to8",budget/pre/(fun(8000000)-fun(1000000)));
  out(tag+".8to40",budget/pre/(fun(40000000)-fun(8000000)));
  out(tag+".13to80",budget/pre/(fun(80000000)-fun(13000000)));
  for(string n:{"32","1e12","1e18","1e20","1e23","1e24"}){
   A N(n);if(10<theta*N)continue;
   A s=angular(theta,N,n=="32"?32:85);
   out(tag+".angular"+n,s);
   out(tag+".N"+n,budget/pre/s);
   if(n=="32"){
    // Independent Bonnet evaluation at a resolvable separation.
    A x=cs(A("0.03")),p=1,q=x,d=(1-x)/2;
    for(int k=1;k<32;k++){A r=((2*k+1)*x*q-k*p)/(k+1);p=q;q=r;d=d+(1-q)/(k+2);}
    A ref=angular(A("0.03"),32,32);assert(arb_overlaps(ref.v,d.v));
   }
  }
  if(tag=="PDS"){
   for(string a:{"1","0.5","0.1","0.03","0.01"}){
    A l=1,r=8000000;
    for(int j=0;j<90;j++){A mid=(l+r)/2,b=A(a)*pre*fun(mid);
     if(b<budget)l=mid;else if(budget<b)r=mid;else throw runtime_error("root");}
    out("PDS.root"+a,err(l,r-l));
   }
  }
 };
 auto budget=[&](A wave,A v2){return -ln(v2)*sq(wave/(2*pi));};
 run("PDS",A("2.2e9")*ly,A("46.6"),budget(A("2.2e-6"),A("0.8")));
 run("PDS30",A("2.2e9")*ly,30,budget(A("2.2e-6"),A("0.65")));
 run("HSTproxy",A("7.9e9")*ly,A("2.4"),sq(A("8e-7")));
 run("HSTz4",A("12.1e9")*ly,A("2.4"),sq(A("8e-7")));
 run("3C273",A("2.0e9")*ly,100,A("2.4")*sq(A("2.2e-6")/(2*pi)));
 A p=4/(9*(1-sq(A("0.7")/A("2.4"))));
 run("HSTannulus",A("12.8e9")*ly,A("0.8"),budget(A("869e-9"),sq((A("0.65")-p)/(1-p))));
 run("3C279",A("5.4e9")*ly,C/A("230e9")*1500000,budget(C/A("230e9"),sq(A(6510)/8800)));
}
A gammaFactor(A n){
 A low=0,high=n,p=A("0.05")/89;
 for(int i=0;i<100;i++){
  A mid=(low+high)/2,t=1;
  assert(arb_is_int(n.v) && 0<n && n<4097);
  for(int j=arf_get_si(arb_midref(n.v),ARF_RND_NEAR)-1;j>=1;--j)t=1+t*mid/j;
  t=1-ex(-mid)*t;
  if(t<p)low=mid;else if(p<t)high=mid;else throw runtime_error("gamma unresolved");
 }
 return n/err(low,high-low);
}
void o4(){
 V v(89),irv(89);
 parallel(89,[&](int i){A x=xof(500+50*i,4000);v[i]=F*kernel(x,1,24).base;irv[i]=v[i]*ir(x);});
 for(string tag:{"H_O4a","H_O4b","L_O4a","L_O4b"}){
  if(!ifstream("data/grid_"+tag+".txt"))continue;
  auto d=load("grid_"+tag);assert(d.size()==89);
  A factor=gammaFactor(d[0][3]);out(tag+".factor",factor);
  for(int model=0;model<2;model++)for(int col=1;col<=2;col++)for(int cut:{2000,4900}){
   A best=A("1e40"),freq;
   for(int i=0;i<89;i++){
    if(cut<d[i][0])continue;
    A bound=d[i][col]*(col==1?A(1):factor)/(model?irv[i]:v[i]);
    if(bound<best){best=bound;freq=d[i][0];}else assert(best<bound);
   }
   string k=tag+(model?".ir":".no")+(col==1?".median":".sim95")+"."+to_string(cut);
   out(k,best);out(k+".Hz",freq);
  }
 }
}
int main(int argc,char**argv){
 assert(argc>=2);prec=stoi(argv[1]);assert(prec==256||prec==512);
 arb_const_pi(pi.v,prec);C=299792458;
 lp=rt(8*pi*A("1.054571817e-34")*A("6.67430e-11")/powr(C,3));tp=lp/(rt(8*pi)*C);
 F=rt(3)*lp/(4*sq(pi)*C);Z=rt(2)*inv(A("0.9"));
 choose.resize(180);
 for(int i=0;i<180;i++){choose[i]=V(i+1);choose[i][0]=1;for(int j=1;j<=i;j++)choose[i][j]=choose[i][j-1]*(i+1-j)/j;}
 if(argc==3){o4();return 0;}
 out("lp_Ginterval",rt(8*pi*A("1.054571817e-34")*A("6.67430e-11 +/- 1.5e-15")/powr(C,3)));out("lp",lp);out("tp",tp);out("z",Z);out("Kratio",kernel(A("0.01"),1,20).base*10000);
 for(string x:{"1.62","1.80"}){
  A v=kernel(A(x),1,60).base*2*rt(3);
  out("peak."+x,v);out("peakIR."+x,v*ir(A(x)));
 }
 for(int f:{1000,3500,4900}){
  A x=xof(f,4000),v=F*kernel(x,1,28).base;
  out("ASD"+to_string(f),rt(v));out("ASDir"+to_string(f),rt(v*ir(x)));
 }
 for(int L:{5,7})for(int f:{15600000,17000000,17600000}){
  A x=xof(f,L),v=F*kernel(x,1,60).base;
  string k="GQuEST."+to_string(L)+"."+to_string(f);
  out(k,L*rt(v));out(k+".ir",L*rt(v*ir(x)));
 }
 for(int f:{460,1000,2000,4900,1000000,2000000,8000000,15460000,17000000}){
  A cutoff=rt(3)*xof(f,1);
  out("p."+to_string(f),cutoff);
  out("bath."+to_string(f),A("1.054571817e-34")*powr(cutoff,3)/(36*powr(pi,3)*lp*C));
  out("hf_eV."+to_string(f),A("6.62607015e-34")*f/A("1.602176634e-19"));
 }
 for(string lab:{"GRB","GW"}){
  A d=lab=="GRB"?A("1.9e9")*A("9.4607e15"):A("1.25e25");
  A dl=rt(d*lp/(16*sq(pi))*ln(d));
  out(lab+".dl",dl);out(lab+".dt",dl/C);out(lab+".phase250",xof(250,dl));
 }
 cout.flush();holo();cout.flush();s5();cout.flush();astro();cout.flush();o4();cout.flush();prl();
}
