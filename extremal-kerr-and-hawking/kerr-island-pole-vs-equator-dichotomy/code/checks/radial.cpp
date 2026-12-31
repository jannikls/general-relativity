// Independent floating diagnostic. Positive spin, unscaled r, regular horizon data,
// Horner transport. Match the conjugate negative-spin series in r at omega*r=46.
#include <complex>
#include <cmath>
#include <algorithm>
#include <cassert>
using R=long double;
using C=std::complex<R>;
using namespace std;
extern "C" double absorption(double aa,double hh,double mm,double ww,double EE) {
 const R a=aa,h=hh,m=mm,w=ww, s=sqrt(1-a*a),p=1+s, k=2*p*w-a*m;
 const R lam=EE+a*w*(a*w-2*m);
 const C i(0,1);
 C y=1,dy=0;
 R u=0,stop=46/w-p;
 constexpr int n=56;
 for(int it=0; u<stop; it++){
  assert(it<600);
  R r=p+u,D=u*(u+2*s),d=2*(u+s),K=k+w*u*(2*p+u);
  C P=(1-h)*d-2.L*i*K, Q=(4*h-2)*i*w*r-lam-2*h;
  R step=it?min({stop-u,u/3,1.6L/w,3*D/abs(P)}):min(s/2,0.5L/w);
  C t[n+2]={}; t[0]=y;t[1]=dy*step;
  for(int j=0;j<=n-(it?2:1);++j){
    R b=j;
    C z=(Q+b*(b+1-2*h-4.L*i*w*r))*t[j];
    if(j) z+=(4*h-2*b)*i*w*step*t[j-1];
    if(!it)t[j+1]=-step*z/((b+1)*(P+b*d));
    else t[j+2]=-step*(step*z/(b+1)+(P+b*d)*t[j+1])/(D*(b+2));
  }
  y=t[n];dy=0;
  for(int j=n;j>0;--j){dy+=y;y+=t[j-1];}
  dy/=step;u+=step;
 }
 R r=p+u,D=u*(u+2*s),K=k+w*u*(2*p+u),b=-2*h-1;
 C z[49]={}; z[0]=1;
 for(int j=1;j<=48;j++){
  R e=b+1-j;
  C src=(e*(e+1+2*h)-lam)*z[j-1];
  if(j>=2)src-=2*(e+1)*(e+1+h+i*a*(a*w-m))*z[j-2]/r;
  if(j>=3)src+=a*a*(e+2)*(e+1)*z[j-3]/(r*r);
  z[j]=i*src/(2*j*w*r);
 }
 C F=0,dF=0;
 for(int j=48;j>=0;--j){F+=conj(z[j]);dF+=(b-j)*conj(z[j])/r;}
 C inc=pow(r,b)*(D*(y*dF-dy*F)+2.L*(i*K+h*(r-1))*y*F)/(2.L*i*w);
 R v=k/w,flux=h==0?v:h==.5L?1:h==1?1/v:1/(v*(v*v+s*s/(w*w)));
 return flux/norm(inc);
}
