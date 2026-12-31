#include "ray.hpp"
#include "mesh.hpp"
struct Vpot {
 B b0,b2,x,u;C b1,p,q;
 Vpot(B z,B y,B e,B eps):u(eps){
  B w=z/2+(sqr(z)-1)*y/4,D=(1-2/(1+sqr(z)))*w;
  x=PI()*(4*w+y+absolute(y));
  b0=7*sqr(w)-e-sqr(u)/4;b2=sqr(D);
  b1=4*D*C(w,u);
  p=sqr(C(4*w+y,-2*u))+sqr(u)/4;
  q=sqr(C(y,2*u))+sqr(u)/4;
 }
 C eval(const Mesh::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
double coarse(B a){double x=a.guess();require(abs(x)<1.e5&&bound(a-realball(x))<realball(1e-10));return x;}
ZD coarse(C c){return {coarse(c.real()),coarse(c.imag())};}
struct Unscaled{
 double b0,b2;ZD b1,p,q;
 Unscaled(const Vpot&v):b0(coarse(v.b0)),b2(coarse(v.b2)),b1(coarse(v.b1)),p(coarse(v.p)),q(coarse(v.q)){}
 ZD eval(const Quick::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
B sharp(B z0,B z1,B y0,B y1,B l,B r,B u0,B u1,int N){
 B z=hull(z0,z1),y=hull(y0,y1),U=hull(u0,u1);
 double h0=1.69/z.guess()+clamp(y.guess(),-.36,.36)*.38+min(.42,max(0.,((l.guess()+r.guess())/2-1)*.19));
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
 B eplain=Rz*(14*bound(sqr(s1)+w*s2)+4*H*bound(b2*C(w,U)+2*b1*s1+W*s2)+2*sqr(H)*bound(sqr(b1)+W*b2))
  +Ry*sqr((sqr(z)-1)/4)*(7+4*D*H+sqr(D*H))+Ru/4;
 B eplus=Rz*bound(32*sqr(s1)+8*C(4*w+y,-2*U)*s2)+Ry*sqr(sqr(z))+Ru*B(15)/4;
 B eminus=Ry+Ru*B(15)/4;

 vector<double>A(N+1),dv(N),delta(N),amin(N),V(N+1);
 Unscaled seed(centerV);
 for(int j=0;j<N;j++){
  A[j]=sqrt(max(.002,abs(seed.eval(g.nodes[j]))));
  require(A[j]>.04&&A[j]<1000);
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
  Unscaled pot(t);
  for(int j=0;j<N;j++){
   ZD tmp=A[j]*A[j]+pot.eval(g.nodes[j]);
   double a=abs(tmp.real())+7e-6,b=abs(tmp.imag())+7e-6;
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

B sumCost(B z0,B z1,Kerr &k,int m,int l,int top,B left,B right,int depth){
 B t=hull(left,right),Z=hull(z0,z1),pi=PI();
 B C=upper(m*(1-1/(1+sqr(Z)))+Z*(B(1)/2-1/(1+sqr(Z)))*t);
 B u=B(1)/m;
 B elo=l*(l+1)-sqr(C)-4*C,ehi=top*(top+1)+4;
 B X=lower(pi*Z*(2*m+Z*t));require(X>0);
 B rate=m*sharp(z0,z1,left*u,right*u,elo*sqr(u),ehi*sqr(u),u,u,168);
 B A=left<0?-right:left,T=large(bound(right),bound(left));
 B cost=(1/pi+2*T)*(exp(small(-2*pi*A,rate))+exp(-X-pi*A))/(2*(1-exp(-2*X)));
 B weightSum;for(int j=l;j<=top;j++)weightSum=weightSum+ceilingG(j,m,C);
 cost=cost*weightSum*(right-left)/(8*sqr(pi)*k.r);
 if(cost<decimal("7e-6")||!depth)return upper(cost);
 if(top>l){
  int mid=(l+top)/2;
  return sumCost(z0,z1,k,m,l,mid,left,right,depth-1)+sumCost(z0,z1,k,m,mid+1,top,left,right,depth-1);
 }
 B ray=left<0?panel(k,l,m,-right,-left,-1,false):panel(k,l,m,left,right,1,false);
 cost=small(cost,ray*(right-left));
 if(cost<decimal("1e-5")||depth<=2)return upper(cost);
 B mid=(left+right)/2;
 return small(upper(cost),sumCost(z0,z1,k,m,l,l,left,mid,depth-1)+sumCost(z0,z1,k,m,l,l,mid,right,depth-1));
}
void job(Row r,ostream &out){
 B z0=B(r[0])/1000000,z1=B(r[1])/1000000;
 int m=r[2],first=r[3],last=r[4];
 Kerr k(hull(z0,z1));
 B c,rest;
 for(int l=first;l<=last;l++){
  rest=rest+adaptive(k,l,m,B(32*m)/100,14,-1,8)+adaptive(k,l,m,4,14,1,7);
 }
 for(int j=-2*m;j<25;j++){
  B step=j<0?B(16)/100:B(16)/100;
  c=c+sumCost(z0,z1,k,m,first,last,j*step,(j+1)*step,8);
 }
 out<<upper(c).str(10)<<" "<<upper(rest).str(10);
}
int main(int,char**v){return parallel(v,v[3],job);}
