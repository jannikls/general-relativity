"""Generate the shared Teukolsky part of the finite quadrature verifier from point.cpp."""
from pathlib import Path
src=Path('src/point.cpp').read_text()
src=src[:src.index(' R thermal=')]
src=src.replace('R eigen(double h,double l,double m,const R&c)','R eigen(double h,double l,double m,const R&c, array<R,17>& moments, R& densityError)')
src=src.replace('j<175','j<124').replace('-160','-102')
src=src.replace('return z.widen(r);',r'''
 // A finite normalized witness in j <= 16. Verify by the residual in the full operator.
 R gap=R(1)/2;
 check(count(z-gap,true)==k&&count(z+gap,false)==k+1,"spectral isolation");
 int M=1+int(16-base);
 R vec[64],D[64],B[64];
 R shift=z+pw(R(2),-25);
 for(int j=0;j<M;j++){D[j]=d[j]-shift;B[j]=e[j];}
 vec[k]=1;
 for(int j=0;j<M;j++){
  D[j+1]=D[j+1]-B[j]*B[j]/D[j];D[j+2]=D[j+2]-f[j]*f[j]/D[j];
  B[j+1]=B[j+1]-B[j]*f[j]/D[j];
 }
 for(int it=0;it<4;it++){
  for(int j=0;j<M;j++){
   if(j+1<M)vec[j+1]=vec[j+1]-B[j]*vec[j]/D[j];
   if(j+2<M)vec[j+2]=vec[j+2]-f[j]*vec[j]/D[j];
  }
  R norm;
  for(int j=M-1;j>=0;j--){
   vec[j]=((vec[j]-B[j]*vec[j+1]-f[j]*vec[j+2])/D[j]).mid();
   norm=norm+vec[j]*vec[j];
  }
  norm=root(norm);check(0<norm,"witness norm");
  for(int j=0;j<M;j++)vec[j]=vec[j]/norm;
 }
 R res=r;
 for(int j=0;j<M+2;j++){
  R y=(d[j]-z)*vec[j]+e[j]*vec[j+1]+f[j]*vec[j+2];
  if(j)y=y+e[j-1]*vec[j-1];
  if(j>1)y=y+f[j-2]*vec[j-2];
  res=res+magR(y);
 }
 // distance between unit vectors <= 2 * residual / gap.
 R delta=4*res;
 R err=3*(res+(1+h*(h+1)+magR(z)+r+V)*delta);
 R sup=0;
 for(int j=0;j<M;j++)sup=sup+root(base+j+.5)*magR(vec[j]);
 densityError=err*(2*sup+err);
 check(densityError<1,"angular residual");
 // For products <v,P_n(X)v>, paths of length <=32 returning to support need at most 16 extra sites.
 R u[64],v[64],aa[64],bb[64];
 for(int j=0;j<M+17;j++){
  double l0=base+j,jp=l0+1;
  aa[j]=l0?R(-m*h)/(l0*(l0+1)):R(0);
  bb[j]=root(R((jp*jp-m*m)*(jp*jp-h*h))/(4*jp*jp-1))/jp;u[j]=vec[j];
 }
 moments[0]=1;
 for(int n=1;n<=32;n++){
  R val;
  for(int j=0;j<M+16;j++){
   R xu=aa[j]*u[j]+bb[j]*u[j+1]+(j?bb[j-1]*u[j-1]:R(0));
   v[j]=((2*n-1)*xu-(n-1)*v[j])/n;
   if(j<M)val=val+v[j]*vec[j];
  }
  swap(u,v);if(n%2==0)moments[n/2]=val;
 }
 return z.widen(r);''')
src=src.replace('string point(Mode job){\n R a(job.spin),w(job.freq);','R point(Mode job,R a,R w,array<R,17>& mu,R& denErr){\n ')
src=src.replace('E=eigen(h,l,m,c)','E=eigen(h,l,m,c,mu,denErr)')
src=src.replace('w<1&&0<w','w<3&&0<w').replace('R(94)/100','R(84)/100').replace('.94 U^2','.84 U^2')
src=src.replace('R lo=-20,hi=100','R lo=-40,hi=100')
src=src.replace('u.d()+t.d()<39.95','u.d()+t.d()<39.95')
Path('src/band.cpp').write_text(src+Path('src/band_tail.in').read_text())
