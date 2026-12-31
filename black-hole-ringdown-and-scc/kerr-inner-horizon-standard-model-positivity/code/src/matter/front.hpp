#include "quick.hpp"
// Two-sided index test independent of residual accuracy. A binary64 bisection
// chooses trial brackets for the compression. Neither endpoint is trusted.
B energy(int M,int k,B c){
 B m=half(M),s=sp();int i0=k,n=i0+28+int(c.guess());
 BS x(n+3),y(n+3),D(n),F(n),G(n),p(n),v(n);
 for(int i=0;i<n+3;i++){
  B j=m+i;
  x[i]=(-s*m)/(j*(j+1));y[i]=sqrt(B(j*j-s*s)*(j*j-m*m)/(B(j*j)*(4*j*j-1)));
 }
 B cc=sqr(c),w=cc+spin2*c;
 vector<double>A(n),R(n),U(n);
 for(int i=0;i<n;i++){
  B j=m+i;D[i]=j*(j+1)+spin2*c*x[i]-cc*(sqr(x[i])+sqr(y[i])+sqr(y[i+1]));
  F[i]=y[i+1]*(spin2*c-cc*(x[i]+x[i+1]));G[i]=-cc*y[i+1]*y[i+2];
  A[i]=D[i].guess();R[i]=F[i].guess();U[i]=G[i].guess();
 }
 double left=-w.guess()-10,right=(m+k).guess()*((m+k).guess()+1)+w.guess()+10;
 for(int k=0;k<52;k++){
  double e=(left+right)/2,p1=1,p2=1,z=0;int neg=0;
  for(int i=0;i<n;i++){
   double a=A[i]-e-z*z/p1-(i>1?U[i-2]*U[i-2]/p2:0);
   z=R[i]-(i?z*U[i-1]/p1:0);p2=p1;p1=a;neg+=a<0;
  }
  (neg>i0?right:left)=e;
 }
 auto count=[&](B t,B cut){
  int neg=0;
  for(int i=0;i<n;i++){
   B a=D[i]-t-(i>=n-2?cut:B()),b=F[i];
   if(i>1)a=a-sqr(G[i-2])/p[i-2];
   if(i){a=a-sqr(v[i-1])/p[i-1];b=b-v[i-1]*G[i-1]/p[i-1];}
   if(has0(a)||!arb_is_finite(a.x))return -1;
   p[i]=a;v[i]=b;neg+=a<0;
  }
  return neg;
 };
 for(double h:{1.e-6,1.e-4,.01,.1}){
  B lo=realball(left-h),hi=realball(right+h);
  B gap=(m+n)*(m+n+1)-w-lo;
  if(gap>0&&count(lo,sqr(w)/gap)==i0&&count(hi,0)==i0+1)return hull(lo,hi);
 }
 throw runtime_error("inertia");
}
struct Vpot {
 B b0,b2,x,u;C b1,p,q;
 Vpot(B z,B y,B e,B eps):u(eps){
  B w=z/2+(sqr(z)-1)*y/4,D=(1-2/(1+sqr(z)))*w;
  x=PI()*(4*w+y+absolute(y));
  b0=7*sqr(w)-e-sqr(u)/4;b2=sqr(D);
  b1=4*D*C(w,sp()*u/2);
  p=sqr(C(4*w+y,-sp()*u))+sqr(u)/4;
  q=sqr(C(y,sp()*u))+sqr(u)/4;
 }
 C eval(const Mesh::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
struct Approx{
 double b0,b2;ZD b1,p,q;
 Approx(const Vpot&v):b0(nearval(v.b0)),b2(nearval(v.b2)),b1(nearval(v.b1)),p(nearval(v.p)),q(nearval(v.q)){}
 ZD eval(const Quick::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
B sharp(B z0,B z1,B y0,B y1,B l,B r,B u0,B u1,int N){
 B z=hull(z0,z1),y=hull(y0,y1),U=hull(u0,u1);
 double h0=min(1.7,1.69/z.guess())+clamp(y.guess(),-.36,.36)*.38+min(.48,max(0.,((l.guess()+r.guess())/2-1)*.19));
 int h=20*int(h0*50+.5);
 const Quick& g=quick(h,N);B H=g.H;
 vector<Vpot> corners;
 for(B zz:{z0,z1})for(B yy:{y0,y1})for(B ee:{l,r}){
  corners.emplace_back(zz,yy,ee,u0);
  if(!arb_equal(u0.x,u1.x))corners.emplace_back(zz,yy,ee,u1);
 }
 int n=corners.size();
 Vpot centerV((z0+z1)/2,(y0+y1)/2,(l+r)/2,(u0+u1)/2);
 // Interpolation defects of the polynomial and polar parts of V/m^2.
 B Z=1+sqr(z),D=1-2/Z,d1=4*z/sqr(Z),d2=4*(1-3*sqr(z))/powi(Z,3);
 B w=z/2+(sqr(z)-1)*y/4,W=D*w;
 B s1=(1+z*y)/2,s2=y/2,b1=d1*w+D*s1,b2=d2*w+2*d1*s1+D*s2;
 B Rz=sqr(z1-z0)/8,Ry=sqr(y1-y0)/4,Ru=sqr(u1-u0)/4;
 B Xerr=Rz*PI()*4*bound(s2);
 B eplain=Rz*(14*bound(sqr(s1)+w*s2)+4*H*bound(b2*C(w,sp()*U/2)+2*b1*s1+W*s2)+2*sqr(H)*bound(sqr(b1)+W*b2))
  +Ry*sqr((sqr(z)-1)/4)*(7+4*D*H+sqr(D*H))+Ru/4;
 B eplus=Rz*bound(32*sqr(s1)+8*C(4*w+y,-sp()*U)*s2)+Ry*sqr(sqr(z))+Ru*B(3)/4;
 B eminus=Ry+Ru*B(3)/4;

 vector<double>A(N+1),dv(N),delta(N),amin(N),V(N+1);
 Approx seed(centerV);
 for(int j=0;j<N;j++){
  A[j]=sqrt(max(.002,abs(seed.eval(g.nodes[j]))));
  require(A[j]>.04&&A[j]<256);
 }
 A[N]=A[0];
 double Xp=up(eplain),Yp=up(eplus),Qp=up(eminus),R=0;
 for(int i=0;i<N;i++){
  double m=min(A[i],A[i+1]),b=abs(A[i+1]-A[i]);
  amin[i]=m;delta[i]=b;dv[i]=(b/g.lo)*(b/g.lo);
  const auto&t=g.nodes[i];
  R+=(Xp+Yp*t.p0+Qp*t.q0)/(2*m);
 }
 B maxG=-10000;
 for(const auto&t:corners){
  double M=up(bound(t.b1)*H+t.b2*(4*sqr(H)-2)),P=up(bound(t.p)),Q=up(bound(t.q)),uu=up(sqr(t.u));
  Approx pot(t);
  for(int j=0;j<N;j++){
   ZD tmp=A[j]*A[j]+pot.eval(g.nodes[j]);
   double a=abs(tmp.real())+5e-8,b=abs(tmp.imag())+5e-8;
   V[j]=a*a+b*b;
  }
  V[N]=V[0];
  double tot=0;
  for(int i=0;i<N;i++){
   double der=dv[i]*uu, U=sqrt(V[i]+der)/(2*A[i]),W=sqrt(V[i+1]+der)/(2*A[i+1]);
   const auto&node=g.nodes[i];
   double cur=M+P*node.dp+Q*node.dq+2*dv[i];
   tot+=(U+W)/2+(delta[i]*(abs(U-W)+1e-10*(U+W))/6+g.hi*g.hi*cur/24)/amin[i];
  }
  double val=(tot+R)*g.hi*(1+1e-9)+1e-20;
  require(isfinite(val)&&val>=0);
  maxG=large(maxG,realball(val)-t.x);
 }
 return upper(maxG+Xerr);
}
