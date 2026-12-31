// Second aggregation, fresh finite-X conversion, signed budgets with Arb.
#include "kernel.hpp"
#include <fstream>
#include <sstream>
using namespace std;
A num(long x){ A r; arb_set_si(r.a,x); return r; }
A rational(string s){
 size_t k=s.find('/');
 return num(stol(s.substr(0,k)))/(k==string::npos?A(1):num(stol(s.substr(k+1))));
}
A pref(A a){return (1+a*a)*sqrt((1+a*a)/(1-a*a))/(2*sq(pi()));}
long floor9(A x){
 A z=low(x*1000000000);return arf_get_si(arb_midref(z.a),ARF_RND_FLOOR);
}
int main(int argc,char**argv){
  check(argc==2,"argument count");
  check(std::string(argv[1])=="256"||std::string(argv[1])=="512","precision");
 prec=atoi(argv[1]);check(prec==256||prec==512,"prec");
 ifstream prices("debits.txt"),idx("index.txt"),radial("gain.txt"),ledger("ledger.txt");
 cout<<"FLINT "<<FLINT_VERSION<<" bits "<<prec<<endl;
 int nj=0;
 for(int k=0;k<56;k++){
  int row=k<45?k:k-11,ref=k>=45;
  auto edge=[](int i){return i<=20?i*74:i<=44?(i+20)*37:2400;};
  A a=q(edge(row),7400),b=q(edge(row+1),7400);
  A Aplus=0,Aminus=0,G=0;
  int i,f,j,n=0,used=0,nlo=0,nhi=0;
  long av,bv;
  A prev=row<19?q(3,10):q(8,25);
  do {
   check(bool(prices>>i>>f>>j>>av>>bv)&&row==i&&f==ref&&av>=0&&bv>=0,"debit input");
   A scale=pow(A(10),-15);
   Aplus=Aplus+num(av)*scale;Aminus=Aminus+num(bv)*scale;
   if(j==-2)nlo++;
   if(j==-3)nhi++;
   if(j<0)continue;
   string l,h,s,t,line;long density;
   check(j==n && bool(idx>>i>>f>>l>>h>>s>>t>>density)&&row==i&&ref==f,"key");
   A x=rational(s),y=rational(t);
   check(arb_overlaps(a.a,rational(l).a)&&arb_overlaps(b.a,rational(h).a)&&arb_overlaps(prev.a,x.a)&&x<y,"cover");
   prev=y;n++;nj++;
   check(bool(getline(radial,line)),"gain count");if(line.substr(0,4)=="fail")continue;
   istringstream str(line);
   double lower;check(bool(str>>lower)&&isfinite(lower),"finite D");if(lower<=0)continue;
   A D;arb_set_d(D.a,lower);
   // Independent bound on the same panel using t >= -2 b/d.
   A X=pi()*(4*x/(b*b)-2*b/sqrt(1-b*b));
   check(A(36)<X,"threshold");
   A U;arb_tanh(U.a,(X/2).a,prec);
   A net=low(U*D-2*(1-U));
   if(0<net){G=G+(y-x)*x*num(density)*net/1000000000;used++;}
  } while(j!=-4);
  check(arb_overlaps(prev.a,q(111,50).a)&&n==(row<19?69:68)*(1+ref)&&nlo>=28&&nhi>=14,"u count");
  long g=floor9(pref(a)*G),ma=-floor9(-pref(b)*Aplus),mb=-floor9(-pref(b)*Aminus);
  long gg,aa,bb,nn;int u,total;string s,t;
  check(bool(ledger>>i>>f>>s>>t>>gg>>aa>>bb>>nn>>u>>total)&&row==i&&ref==f,"ledger");
  check(total==n&&used==u&&gg-aa-bb==nn&&labs(gg-g)<=1&&labs(aa-ma)<=1&&labs(bb-mb)<=1,"dual sums");
  cout<<row<<" "<<ref<<" "<<edge(row)<<" "<<edge(row+1)<<" "<<g<<" "<<ma<<" "<<mb<<" "<<g-ma-mb<<" "<<used<<" "<<total<<endl;
 }
 string extra;
 check(nj==4575&&!(idx>>extra)&&!(radial>>extra)&&!(prices>>extra)&&!(ledger>>extra),"EOF");
 cout<<"PASS "<<nj<<endl;
}
