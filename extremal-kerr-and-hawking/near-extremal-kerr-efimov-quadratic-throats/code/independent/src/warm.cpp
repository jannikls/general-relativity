#include "solver.hpp"
// Only the direct determinant brackets certify the roots. Newton predicts centers.
int main(int argc,char** argv){
 prec=stoi(argv[1]);flint_set_num_threads(1);
 cout<<"FLINT "<<flint_version<<endl;
 Spectrum op(prec==256?53:81);
 Phase p(op,"2.3"); R prev;
 for(int n=0;n<6;n++){
  R e=p.E(n),z=center(e),h("1e-12");
  for(int j=0;j<4;j++){
   R step=z*h;
   z=center(z-2*step*shoot(op,p.mu,z)/(shoot(op,p.mu,z+step)-shoot(op,p.mu,z-step)));
  }
  R pad=z*R("1e-32");
  R l=shoot(op,p.mu,z-pad),r=shoot(op,p.mu,z+pad);
  check(l.sign()*r.sign()==-1,"warm bracket");
  R x=grow(z,pad),t=x/(4*pi()*(1+x));
  cout<<"WARM "<<n<<" "<<x.str(36)<<" "<<t.str(36)<<" "<<(x/e-1).str(28)<<" "<<l.str(8)<<" "<<r.str(8)<<endl;
  if(n)cout<<"RATIO "<<n-1<<" "<<(prev/t/exp(pi()/p.s)-1).str(23)<<endl;
  prev=t;
 }
 cout<<"DONE"<<endl;
 flint_cleanup();
}
