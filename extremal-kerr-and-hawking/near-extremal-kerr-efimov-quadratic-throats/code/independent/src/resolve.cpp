#include "precision.hpp"
int main(int argc,char** argv){
 prec=1152;flint_set_num_threads(1);
 cout<<"FLINT "<<flint_version<<" BITS "<<prec<<endl;
 Spectrum op(119);
 for(int j=1;j<argc;j++){
  Phase p(op,argv[j]);
  for(int n=20;n>=10;n--){
   R e=p.E(n),h("1e-12"),v=shoot(op,p.mu,e);
   R z=center(h*v/(v-shoot(op,p.mu,e*(1+h))));
   R pad=sup(z)*R("1e-7");
   check(z<0&&pad>0,"offset");
   R l=shoot(op,p.mu,e*(1+z-pad)),r=shoot(op,p.mu,e*(1+z+pad));
   check(l.sign()*r.sign()==-1,"bracket");
   cout<<"DIRECT "<<argv[j]<<" "<<n<<" "<<e.str(144)<<" "<<z.str(20)<<" "<<pad.str(14)<<" "<<l.str(8)<<" "<<r.str(8)<<endl;
  }
 }
 cout<<"DONE"<<endl;flint_cleanup();
}
