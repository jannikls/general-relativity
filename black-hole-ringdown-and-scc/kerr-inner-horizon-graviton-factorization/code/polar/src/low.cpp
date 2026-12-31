#include "radial.hpp"
// B^2 is the outer outgoing -> inner ingoing probability. Algebraically
// cancel |p| against the inner current BEFORE enclosing the integrand.
B integrand(const Kerr&k,int l,B w,B rad,bool box){
 auto eig=angular(2,2,l,k.a*w);
 B d=k.d,D=4*sqr(d),c=k.a*w;
 B dv=k.a*rad*(4+2*(c+k.a*rad));
 require(4*dv<eig.gap);
 C z=inflate(C(w),rad),Q=inflate(C(eig.E),dv)+sqr(k.a*z)-4*k.a*z;
 C h=2*k.r*z-2*k.a,t=2*k.t*z-2*k.a;
 Jet a=series(k,2,2,1,false,z,Q,box),b=series(k,2,2,-1,false,z,Q,box);
 C F=star(2,2,k.a,d,z,Q);
 B X=PI()*lower(t.real())/d;
 require(X>0);
 if(!box){
  B H=h.real(),K=t.real(),p=H/(2*k.r);
  B I=norm(wedge(a.y,b.y))*sqr(D)*F.real()/
    (2*k.r*(4*sqr(H)+D)*(4+sqr(H/d))*powi(d,4)/4*16*K*(D+sqr(K))*(D+4*sqr(K)));
  require(F.real()>0);
  return ((I+p/2)*tanh(PI()*K/(2*d))-p*coth(PI()*p/k.h)/2)*eig.pole;
 }
 auto pairmag=[](C t,B x){return floorMag(t+C(0,x))*floorMag(t-C(0,x));};
 B den=2*k.r*4*pairmag(h,d)*pairmag(h,2*d)*sqr(d)/4*64*floorMag(t)*pairmag(t,2*d)*pairmag(t,d);
 require(den>0);
 B I=sqr(a.val*b.der+a.der*b.val)*sqr(D)*bound(F)/den;
 B P=bound(h)/(2*k.r);
 require(rad<k.h);
 B thermal=k.h/PI()+PI()*sqr(P)/(3*k.h*(1-sqr(rad/k.h)));
 B v=c+k.a*rad;
 return bound(2*sqr(2+bound(eig.E)+dv+sqr(v)+4*v)*((I+P/2)*coth(X/2)+thermal/2));
}
int main(int argc,char**argv){
 require(argc==8);
 bits=atoi(argv[1]);int spin=atoi(argv[2]),l=atoi(argv[3]),n=atoi(argv[7]),count=atoi(argv[6]);
 Kerr k(spin);
 B start=B(atoi(argv[4]))/1000,end=B(atoi(argv[5]))/1000,hw=(end-start)/(2*count);
 B sum,E;
 vector<B> X(n),W(n);
 for(int j=0;j<n;j++)arb_hypgeom_legendre_p_ui_root(X[j].x,W[j].x,n,j,bits);
 for(int t=0;t<count;t++){
  B mid=start+(2*t+1)*hw;
  try{
   B M=integrand(k,l,mid,17*hw/8,true);
   E=E+32*hw*M/(3*powi(B(4),2*n));
   for(int j=0;j<n;j++)sum=sum+W[j]*hw*integrand(k,l,mid+hw*X[j],0,false);
  }catch(const exception&e){cerr<<spin<<" "<<l<<" "<<mid.str()<<" "<<e.what()<<endl;return 1;}
 }
 cout<<"LOW "<<bits<<" "<<spin<<" "<<l<<" "<<argv[4]<<" "<<argv[5]<<" "<<count<<" "<<n<<" "<<(k.f*sum).str(20)<<" quad "<<(k.f*E).str(6)<<" lower "<<lower(k.f*inflate(sum,E)).str(17)<<endl;
}
