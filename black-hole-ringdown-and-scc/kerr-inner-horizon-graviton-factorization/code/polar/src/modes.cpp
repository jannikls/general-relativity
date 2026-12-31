#include "radial.hpp"
// Compute the physical up ratio independently of the inner connection.
// Follow both exterior columns vertically, using a common factored ODE.
// Sign of the outgoing logarithmic derivative bounds the top end condition.
C reflection(const Kerr&k,int s,int m,B w,B Q){
 B d=k.d,D=2*d,K=2*k.t*w-m*k.a,Km=2*k.r*w-m*k.a;
 C I(0,1),iw=I*w,mu=-I*K/D,nu=s-I*Km/D,t=mu+nu;
 C A=2*(t+1-s)+2*D*iw,L=D*(2*mu+1-s);
 C B0=t*(t+1-2*s)+D*iw*(2*mu+1-s)+4*sqr(w)*(k.t+1)-2*m*k.a*w+2*s*iw*d-Q+s*(s-1);
 C B1=2*iw*(t+1)+4*sqr(w);
 Vec U[2];
 for(int j=0;j<2;j++){
  U[j]=series(k,s,m,1,j==0,C(w),C(Q),false,true,true).y;
  U[j][1]=(U[j][1]-(mu+nu/3+iw*d)*U[j][0])/d;
 }
 B height,goal=150/w;
 int N=bits/2+68;
 while(height<goal){
  C x(d,height),del=x*(D+x),D1=2*x+D;
  C a=L+x*(A+2*iw*x),ap=A+4*iw*x,b=B0+B1*x;
  B step=small(mag(x)/6,7/w);
  C e=I*step;
  B q=B(4)/5,j=N-1;
  B r1=step*(bound(D1)+bound(a)/j),r2=sqr(step)*(1+bound(ap)/j+bound(b)/sqr(j)),r3=powi(step,3)*(2*w/j+bound(B1)/sqr(j));
  require(r1+r2/q+r3/sqr(q)<q*floorMag(del));
  C a0=-e*a/del,a1=-e*D1/del,b0=-sqr(e)*b/del,b1=-sqr(e)*ap/del,b2=-sqr(e)/del,c0=-e*sqr(e)*B1/del,c1=-2*iw*e*sqr(e)/del;
  for(Vec& Y:U){
   C u,v=Y[0],z=e*Y[1],sum=v+z,der=z;
   for(int n=0;n<N-1;n++){
    C next=((n+1)*(a0+n*a1)*z+(b0+n*b1+n*(n-1)*b2)*v+(c0+(n-1)*c1)*u)/((n+1)*(n+2));
    u=v;v=z;z=next;
    sum=sum+z;der=der+(n+2)*z;
   }
   B tail=large(bound(z),large(q*bound(v),sqr(q)*bound(u)));
   Y={inflate(sum,4*tail),inflate(der,(4*N+20)*tail)/e};
  }
  height=height+step;
 }
 B R=height;
 // Re(-qhat)>0 for every height >=R. Compare K/Delta with w.
 B f=(2*w*(R+3)+abs(m)*k.a)/sqr(R);
 B dev=f*(2*w+f)+(bound(Q)+bound(B(s*s-1))*sqr(d/R)+2*s*(R+3)*(w+f)+4*s*w*(R+3))/sqr(R);
 require(dev<sqr(w));
 C x(d,R),del=x*(D+x);
 C ld=U[0][1]/U[0][0]+iw+mu/x+nu/(D+x)+(1-s)*(2*x+D)/(2*del);
 B slope=-ld.imag();require(slope>0);
 B amp=norm(U[0][0])*exp(-2*w*R-PI()*(bound(mu.imag())+bound(nu.imag())))*powi(norm(1+x/D),s);
 B W=mag(s+2*I*K/D)*D/powi(D,s);
 B delta=W/(amp*mag(del)/powi(mag(del),s)*slope);
 return inflate(-U[1][0]/U[0][0],delta);
}
B incoming(int s,B K,B D){return s==0?K:(s==1?1/K:1/(K*(4*sqr(K)+D)));}
int killed[5]={};
void run(int sp,int s,int l,int m,int milli){
 Kerr k(sp);B a=k.a,d=k.d,w=B(milli)/1000,D=4*sqr(d);
 B h=2*k.r*w-a*m,t=2*k.t*w-a*m,p=h/(2*k.r);
 B Q=angular(s,m,l,a*w,true).E+sqr(a*w)-2*m*a*w,F=star(s,m,a,d,w,Q);
 require(F>0&&(!has0(t))&&!has0(p));
 B fi=incoming(s,t,D),fo=s==0?t:(s==1?4*t*(D+4*sqr(t))/(D*F):16*t*(D+sqr(t))*(D+4*sqr(t))/(sqr(D)*F));
 B hi=incoming(s,h,D);
 auto sol=[&](int side,bool in){return series(k,s,m,side,in,C(w),C(Q),false,true).y;};
 Vec out=sol(-1,false);
 C det=wedge(sol(-1,true),out);
 C Ai=wedge(sol(1,true),out)/det,Ao=wedge(sol(1,false),out)/det;
 int eq=(p>0)==(t>0)?1:-1;
 B ai=eq*norm(Ai)*hi/fi,ao=eq*norm(Ao)*hi/fo;
 require(has0(ai-ao-eq)&&ai>0&&ao>0);
 C r=reflection(k,s,m,w,Q);
 B rr=norm(r)*fi/fo,G=1-rr;
 require(G*t>0);
 bool sup=t<0;
 B X=(sup?-1:1)*PI()*t/d,Y=(p<0?-1:1)*PI()*h/d;
 B n=eq>0?ao:ai,ny=1/expm1(2*Y),nx=1/expm1(2*X);
 B cross=2*(s%2?-1:1)*eq*(Ai*r*conj(Ao)).real()*hi/fo/sinh(X);
 B raw=(coth(X)*ao+(rr*coth(X)+(sup?-G:G))*ai+cross-coth(Y))/2;
 B scale=(p<0?-p:p),prod=(sup?-G*(1+n+ny):G*(n-ny));
 B rel=bound((raw-prod)/prod);
 cout<<"MODE "<<sp<<" "<<s<<" "<<l<<" "<<m<<" "<<milli<<" "<<(sup?"S":(p<0?"M":"P"))<<" G "<<G.str(12)<<" n "<<n.str(12)<<" cov "<<(scale*raw).str(15)<<" prod "<<(scale*prod).str(15)<<" err "<<rel.str(6)<<endl;
 require(has0(raw-prod)&&rel<decimal("1e-40")&&(!sup||raw>0));
 B bad[]={sup?-G*(1+n+nx):G*(n-nx),sup?1+n+ny:n-ny,prod+G,prod-G,raw-cross};
 for(int j=0;j<5;j++)if(!has0(raw-bad[j]))killed[j]++;
}
int main(int argc,char**argv){
 require(argc>=2);bits=atoi(argv[1]);
 if(argc==7){run(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),atoi(argv[5]),atoi(argv[6]));return 0;}
 for(int s:{2,1,0})for(int sp:{500,900,956,990}){
  int w=sp==500?190:(sp==900?450:(sp==990?820:580));
  run(sp,s,2,2,w);run(sp,s,2,2,sp==500?750:980);
  run(sp,s,2,2,sp==500?3800:(sp==990?1180:(sp==956?1440:1700)));
 }
 for(auto p:vector<array<int,4>>{
   {900,3,2,510},{900,3,2,780},{900,4,2,1600},{500,3,2,220},
   {500,4,2,850},{900,3,3,820},{900,3,3,1100},{900,2,1,270},
   {900,2,1,500},{900,2,1,900},{900,2,0,310},{500,2,-1,400},
   {900,2,2,390},{900,2,2,550},{900,2,2,610},{500,2,2,130},
   {500,2,2,255},{956,2,2,670},{900,2,2,680},{900,2,2,1500},{900,2,2,1600}})
   run(p[0],2,p[1],p[2],p[3]);
 for(int j=0;j<5;j++){require(killed[j]>0);cout<<"REJECT "<<j<<" "<<killed[j]<<endl;}
}
