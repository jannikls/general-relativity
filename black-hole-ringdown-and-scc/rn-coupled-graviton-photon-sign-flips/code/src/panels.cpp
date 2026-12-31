#include "modes.hpp"
#include <flint/arb_poly.h>
#include <flint/acb_dft.h>
struct Poly{
 arb_poly_t z; int n;
 Poly(int n_=0):n(n_){arb_poly_init(z);}
 Poly(const Poly&b):Poly(b.n){arb_poly_set(z,b.z);}
 ~Poly(){arb_poly_clear(z);}
 void put(int k,R a){arb_poly_set_coeff_arb(z,n+k,a.z);if(k)arb_poly_set_coeff_arb(z,n-k,a.z);}
 R get(int k)const{R a;arb_poly_get_coeff_arb(a.z,z,n+k);return a;}
 R bound()const{R s=abs(get(0));for(int i=1;i<=n;i++)s=s+2*abs(get(i));return up(s);}
 R mean()const{R s=get(0);for(int i=2;i<=n;i+=2)s=s+2*get(i)/(1-i*i);return s;}
};
Poly operator*(const Poly&a,const Poly&b){
 Poly c(a.n+b.n);arb_poly_mul(c.z,a.z,b.z,prec);return c;
}
Poly operator*(int m,const Poly&a){Poly c(a.n);arb_poly_scalar_mul(c.z,a.z,R(m).z,prec);return c;}
Poly operator+(const Poly&a,const Poly&b){
 Poly c(std::max(a.n,b.n));
 for(int i=0;i<=c.n;i++)c.put(i,(i>a.n?R(0):a.get(i))+(i>b.n?R(0):b.get(i)));
 return c;
}
Poly interpolate(const std::vector<R>&Y){
 int n=Y.size()-1;acb_ptr v=_acb_vec_init(2*n),u=_acb_vec_init(2*n);
 for(int j=0;j<2*n;j++)acb_set_arb(v+j,Y[j<=n?j:2*n-j].z);
 acb_dft(u,v,2*n,prec);Poly P(n);
 for(int j=0;j<=n;j++){R r;acb_get_real(r.z,u+j);P.put(j,r/(j==n?4*n:2*n));}
 _acb_vec_clear(u,2*n);_acb_vec_clear(v,2*n);return P;
}
std::pair<R,R> analytic(Mode&M,R a){
 R W=7*a/3,r=8+(M.l+1)/a,k=M.l+4;
 auto A=M.germ(M.p,M.d,W,2,true),B=M.germ(M.m,M.d,W,2,false);
 R I=A.first*B.second+B.first*A.second;
 R r0=M.p+M.d;
 auto g=[&](R t){return k*sqrt((t-M.p)*(t-M.m))/sq(t);};
 auto ac=[&](R t){return log(t-1+sqrt((t-M.p)*(t-M.m)));};
 R growth=k*(ac(r)-ac(r0))+4*a*(M.tort(r)-M.tort(r0))/3;
 R var=sqrt((r-M.p)*(r-M.m)/((r0-M.p)*(r0-M.m)))*sq(r/r0);
 R norm0=g(r0)*A.first+A.second;
 R J=M.J(r);
 R E=norm0*var*exp(growth+J*3/(2*a))*(1+(J+2*W)/g(r));
 return {I,E};
}
R panel(Mode&M,R a,int order,int minN,int &n,int guard){
 auto [Imax,Emax]=analytic(M,a);
 R ma=maxR(Imax,Emax);
 n=std::max(minN,(int)std::ceil((log(ma)+guard).val()/std::log(3.0)));
 n=(n+7)/8*8;
 need(n>0&&n<=2500,"bad n");
 R u=2/power(3,n),ei=u*Imax,ee=u*Emax,ed=u;
 std::vector<R> ir,ii,er,ej,d,q;
 for(int i=0;i<=n;i++){
  R w=a*(3+cos(pi()*i/n))/2;
  auto [I,E]=M.node(w,order);
  R D=exp(-2*M.z*w);
  ir.push_back(I.re());ii.push_back(I.im());er.push_back(E.re());ej.push_back(E.im());
  R h=w*(norm(I)-4*sq(w)*D/(1-D))/norm(E);
  need(arb_is_finite(h.z),"node");R hmid;arb_get_mid_arb(hmid.z,h.z);
  q.push_back(hmid);d.push_back(D);
 }
 Poly irp=interpolate(ir),iip=interpolate(ii),erp=interpolate(er),ejp=interpolate(ej);
 Poly Q=interpolate(q),D=interpolate(d),O(0),T(1);
 T.put(0,3*a/2);T.put(1,a/4);O.put(0,1);
 Poly V=O+(-1)*D,J=irp*irp+iip*iip,K=erp*erp+ejp*ejp;
 Poly residual=Q*K*V+(-1)*(T*J*V)+4*(T*T*T*D);
 R ri=irp.bound()+iip.bound(),re=erp.bound()+ejp.bound();
 R jerr=ei*(2*ri+ei),kerr=ee*(2*re+ee);
 R t=2*a,rest=residual.bound()+Q.bound()*(kerr+K.bound()*ed)+t*(jerr+J.bound()*ed)+4*power(t,3)*ed;
 R kmin=maxR(4*sq(a),2*K.get(0)-K.bound()-kerr);
 R error=rest/(kmin*(1-exp(-2*M.z*a)));
 R value=Q.mean();
 arb_add_error(value.z,error.z);
 return value*a;
}
int main(int argc,char**argv){
 need(argc==10,"Q l type prec order minN base from to");
 prec=atoi(argv[4]); Mode M(argv[1],atoi(argv[2]),atoi(argv[3]));
 for(int j=atoi(argv[8]);j<atoi(argv[9]);j++){
  R a=R(argv[7])*(j<0?1/power(2,-j):power(2,j));int n;
  R v=panel(M,a,atoi(argv[5]),atoi(argv[6]),n,std::string(argv[1]).size()>6?86:42);
  R T=v*(2*M.l+1)/(4*sq(pi()*M.m))*(M.type?R(1):R(1)/2);
  need(arb_is_finite(T.z),"bad integral");
  printf("%s %d %d %ld %s %d %d %s\n",argv[1],M.l,M.type,prec,argv[7],j,n,T.str(23).c_str());fflush(stdout);
 }
}
