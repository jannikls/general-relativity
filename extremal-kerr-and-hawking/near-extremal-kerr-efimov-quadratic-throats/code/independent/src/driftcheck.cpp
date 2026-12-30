#include "solver.hpp"
int main(int argc,char** argv){
 try{
  prec=stoi(argv[1]);flint_set_num_threads(1);
  cout<<"FLINT "<<flint_version<<endl;
  Spectrum op(prec==256?53:81);
  auto margin=[&](R m){return op.nu(m)-sq(m);};
  R x("2.55"),h("1e-9"),pad("1e-43");
  for(int j=0;j<7;j++)x=center(x-2*h*margin(x)/(margin(x+h)-margin(x-h)));
  check(margin(x-pad)>0&&margin(x+pad)<0,"marginal");
  cout<<"MARG "<<grow(x,pad).str(46)<<" "<<(sqrt(R(2))*grow(x,pad)).str(46)<<endl;
  ifstream f("roots.txt");int k,n,cnt=0;string id;
  while(f>>k>>id>>n){
   Phase p(op,id);
   R err=p.E(n)/R("1e-"+to_string(k))-1;
   check(sup(err)<(k==2?R(".0014"):R(".00006")),"anchor");
   cout<<"PRED "<<k<<" "<<id<<" "<<n<<" "<<err.str(22)<<endl;
   cnt++;
  }
  check(cnt==27,"anchors");
  for(string id:{"1.4","2.3","1.0","1.4366","0.5","2.0"}){
   int j=(id=="2.3"||id=="0.5")?3:6;
   Phase p(op,id);
   R last;
   for(int i=j;i<=j+1;i++){
    R e=p.E(i),q("1e-14");
    R origin=shoot(op,p.mu,e);
    R z=center((2*q)*origin/(shoot(op,p.mu,e*(1-q))-shoot(op,p.mu,e*(1+q))));
    R rad=sup(z)*R("2e-11");
    R l=shoot(op,p.mu,e*(1+z-rad)),r=shoot(op,p.mu,e*(1+z+rad));
    check(l.sign()*r.sign()==-1,"early signs");
    R off=grow(z,rad);
    cout<<"EARLY "<<id<<" "<<i<<" "<<off.str(20)<<" "<<l.str(8)<<" "<<r.str(8)<<endl;
    if(i>j)cout<<"DELTA "<<id<<" "<<(off/sq(e)-last).str(15)<<endl;
    last=off/sq(e);
   }
  }
  cout<<"DONE"<<endl;
 }catch(exception&x){cerr<<"FAIL "<<x.what()<<endl;return 1;}
 flint_cleanup();
}
