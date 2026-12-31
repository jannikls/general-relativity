B tiny(Kerr& k,B W,int m){
 B L=log(1/(2*k.d*W)),s=(2*hull(0,W)-m*k.a)/k.d;
 B e=B(25)/4-4*k.a*W-sqr(k.a*W)-8*sqr(W)-2*k.d*W;
 require(e-4-1>1 && e-(B(15)/4)*sqr(1/cosh(L))-4*bound(s)/cosh(L)>5);
 // At z=2 start both comparisons, constant potential 1 down to L.
 B cp=exp(-2*B(1))/32,cm=exp(-2*B(1))*sqrt(B(8));
 B y[2]={cp*4,cm*4},p[2]={cp*3,cm*3};
 int n=200; B dx=L/n;
 for(int i=0;i<n;i++){
   B x=dx*hull(i,i+1),S=1/cosh(x),H=tanh(x);
   for(int j=0;j<2;j++){
    B low=large(1,lower(e-1+(sqr(s)-B(15)/4)*sqr(S)+(j?-4:4)*s*S*H));
    B z=sqrt(low),c=cosh(z*dx),a=sinh(z*dx),v=y[j];
    y[j]=v*c+p[j]*a/z;p[j]=p[j]*c+v*z*a;
   }
 }
 return lower(PI()*s+log((y[0]*p[1]+y[1]*p[0])/2));
}
// analytic bound for A on a complex frequency disk. Use t real throughout.
B extmajor(Kerr&k,int m,B w,B rad,C Q,int l){
 C z=inflate(C(w),rad),L=C(0,2*k.d)*z,a=6-C(0,4*k.t)*z;
 C b=-2*z*(2*k.t*z-m*k.a)-3*L,c=6-Q-C(0,10*k.t)*z;
 B j=3-2*k.t*rad/k.d;require(j>0);
 B base=2*k.d*(w-rad);require(base>0);
 B t=base/8,prev,h=1,U=1,V;
 for(int n=1;n<=40;n++){
   B r=((bound(c)+(n-1)*(bound(a)+n))*h*t+(2*n+6)*sqr(t)*prev)/(n*(n-1+j)*base);
   prev=h;h=upper(r);U=U+h;V=V+n*h;
 }
 require((1+bound(a)/40+bound(c)/1600+2*t*(B(2)/40+B(10)/1600))*t<base/2);
 B scale=l+2,norm0=U+2*h+prev+(V+44*(2*h+prev))/scale;
 B G,T=32;
 while(t<T){
  B t1=small(T,5*t/4),r=hull(t,t1);
  C P=2*r+(a+2*L)+(b+L*(a+2*L))/(r-L);
  C J=r*(10*r+c)/(r-L);
  B sep=sqrt(sqr(base)+sqr(large(0,t-2*k.d*rad)));
  B u=small(upper(1-P.real()),upper(-5+4*rad-2*t+2*k.d*(w+rad)*(3+(bound(2*k.r*w-m*k.a)+2*k.r*rad)/k.d)/sep));
  B v=small(bound(scale-J/scale),scale+t1*(10*t1+bound(c))/(sep*scale));
  G=G+log(t1/t)*upper((u+sqrt(sqr(u)+sqr(v)))/2);
  t=t1;
 }
 C A=a-10,B0=b+10*L,P=c-5*a+30,R=-5*b-30*L;
 B u=bound(L)/T;
 B alpha=lower(2-(bound(A+2*L)+bound(B0)/T)/(T*(1-u)));require(alpha>1);
 B beta=upper((bound(P)+bound(R)/T)/(1-u));
 return upper(norm0*exp(G+beta/(alpha*T))*powi(T,5)*(1+(5+scale)/(alpha*T)));
}
B thermal(B p,B k){
 if(!has0(p))return p/expm1(2*PI()*p/k);
 return inflate(k/(2*PI()),bound(p));
}
struct Gauss{
 BS x,y;
 Gauss(int n):x(n),y(n){
  for(int j=0;j<n;j++)arb_hypgeom_legendre_p_ui_root(x[j].x,y[j].x,n,j,bits);
 }
};
const Gauss& rule(int n){
 thread_local map<pair<int,int>,Gauss> table;
 auto key=make_pair(bits,n);auto it=table.find(key);
 if(it==table.end())it=table.emplace(key,Gauss(n)).first;
 return it->second;
}
struct Cell{
 Kerr k;int l,m;
 B w,r,rad,gmax,Jmax,AM;
 Cell(Kerr k,int l,int m,B w,B r):k(k),l(l),m(m),w(w),r(r){}
 // Bernstein rho=3 ellipse within disk 5r/3
 bool ok(bool ext){
  rad=5*r/3;
  B dv=k.a*rad*(4+2*k.a*(w+rad));
  if(!(dv<B(31)*l/100 && rad<k.h*B(4)/5))return false;
  B K=2*k.t*w-m*k.a;
  if(ext)return rad<B(7)*w/10 && 2*k.t*rad<k.d*B(9)/10;
  return K>2*k.t*rad;
 }
 void bounds(bool ext){
  B d=k.d,c=k.a*w,dv=k.a*rad*(4+2*k.a*(w+rad));
  auto eig=angular(2,m,l,c,false,12);
  B gap=eig.gap/2;
  require(dv<gap);
  gmax=upper(gap/(gap-dv)*sqr(1+bound(eig.E)+gap+4*(c+rad)+sqr(c+rad)));
  C z=inflate(C(w),rad),Q=inflate(C(eig.E),dv)+sqr(k.a*z)-2*m*k.a*z;
  C H=2*k.r*z-m*k.a,K=2*k.t*z-m*k.a;
  if(ext)AM=extmajor(k,m,w,rad,Q,l);
  auto a=series(k,2,m,1,false,z,Q,true),b=series(k,2,m,-1,false,z,Q,true);
  B D=4*sqr(d);
  auto pa=[](C t,B x){return floorMag(t+C(0,x))*floorMag(t-C(0,x));};
  B den=2*k.r*4*pa(H,d)*pa(H,2*d)*sqr(d)/4*64*pa(K,2*d)*pa(K,d);
  require(den>0);
  B I=sqr(a.val*b.der+a.der*b.val)*sqr(D)*bound(star(2,m,k.a,d,z,Q))/den;
  B P=bound(H)/(2*k.r);
  B T=k.h/PI()+PI()*sqr(P)/(3*k.h*(1-sqr(rad/k.h)));
  Jmax=upper(gmax*(I+(1+bound(K))*(P+T)));
  if(!ext)Jmax=upper(Jmax/floorMag(K));
  require(arb_is_finite(Jmax.x));
 }
};
struct Budget{
 B plain,scatter,vsmall,tail,err;
 int gn=0,an=0;
};
B quad(Cell&c,B goal,Budget&b){
 c.bounds(false);
 int n=max(6,1+int((log(8*c.Jmax/goal)/log(B(9))).guess()));
 require(n<500&&8*c.Jmax<goal*powi(B(9),n));
 auto&g=rule(n);Kerr k=c.k;int m=c.m,l=c.l;
 B val,sum;
 for(int i=0;i<n;i++){
  B w=c.w+c.r*g.x[i],p=w-m*k.u,K=2*k.t*w-m*k.a,a=k.a*w;
  auto eig=angular(2,m,l,a,false,12);
  B Q=eig.E+sqr(a)-2*m*a,I=reduced(k,m,w,Q)/K;
  B mult=g.y[i]*poleval(eig,m);
  val=val+mult*(I-thermal(p,k.h));
  sum=sum+mult*(I+p/2);
 }
 B X=PI()*(2*k.t*(c.w-c.r)-m*k.a)/k.d;
 require(X>0);
 B err=upper(goal+2*(bound(sum)+goal)/expm1(X));
 b.gn+=n;
 return k.f*c.r*inflate(val,err);
}
