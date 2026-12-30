// Periodic norm and quadratic majorant adapted from trace.cpp. Variables now u=m/n and t=omega/n.
#include <arb_core.hpp>
#include <cmath>
#include <iostream>
#include <sstream>
using namespace enclosure;
using R=Arb; using Z=Acb;
R frac(int i,int j){return R(i)/j;}
R sq(const R& x){return x*x;}
R ex(R x){R y;arb_exp(y.v,x.v,precision);return y;}
R ln(R x){R y;require(x>0,"log");arb_log(y.v,x.v,precision);return y;}
R mx(R x,R y){R z;arb_max(z.v,x.v,y.v,precision);return z;}
R mn(R x,R y){return -mx(-x,-y);}
double approx(R x){return arf_get_d(arb_midref(x.v),ARF_RND_NEAR);}
R norm2(const Z& z){return sq(z.re())+sq(z.im());}
constexpr int steps=144;
struct Geometry {
 R a,d,O,beta,dx;
 Geometry(int spin):a(frac(spin,100)),d(sqrt(1-a*a)),O((1+d)/(2*a)),beta(2*pi()*(1-d)/d),dx(pi()/steps){}
};
using Vector=std::array<R,5>;
struct Form {
 R Q[5][5],H,err[4];
 double D[5][5]{},hd{};
 struct Point{Z B,M,P,dM,dP,ddM,ddP;};
 static Point point(const Geometry& g,R s,R phi){
    Z sh,ch; acb_sinh_cosh(sh.v,ch.v,Z(s,phi).v,precision);
    Z B=sh*g.d,r=ch*g.d+1,C=ch/sh,D=r*r+g.a*g.a;
    Z M=-g.a/B,P=D/B;
    Z dM=-M*C,dP=2*r-P*C;
    Z ddM=-dM*C+M/(sh*sh),ddP=2*B-dP*C+P/(sh*sh);
    return {B,M,P,dM,dP,ddM,ddP};
 }
 Form(const Geometry& g,R u,R b,R s){
   R t=b, A=g.a*t;
   R v=1-2*u*A+sq(A)-(u>A?(1-u)*(u-sqrt(mx(0,sq(u)-sq(A)))):sq(A)/2);
   R oldW,oldNorm; std::array<Z,5> prev;
   for(int i=0;i<=steps;i++){
     auto p=point(g,s,i*g.dx);
     Z k=p.M*u+p.P*b,U=k*k-v;
     R W=mid(mx(frac(18,1000),abs(U))); require(W>0,"W");
     R norm=norm2(U+W)/W;
     std::array<Z,5> f{Z(W),p.M*p.M,2*p.M*p.P,p.P*p.P,Z(-1)};
     if(i){
       R dw=(W-oldW)/(2*g.dx);
       R der=sq(dw)*(1/sq(W)+1/sq(oldW))/2;
       R weight=mid(mx(frac(8,100),sqrt((oldNorm+norm)/2+der/256)));
       require(weight>0,"weight");
       R factor=g.dx/(4*weight);
       Q[0][0]=Q[0][0]+g.dx*weight/2;
       H=H+2*factor*der;
       for(int j=0;j<5;j++)for(int l=0;l<=j;l++){
         auto gram=[&](auto &w){return w[j].re()*w[l].re()+w[j].im()*w[l].im();};
         Q[j][l]=Q[j][l]+factor*(j==l?1:2)*(gram(f)/W+gram(prev)/oldW);
       }
       auto z=point(g,s,hull((i-1)*g.dx,i*g.dx));
       R e=g.dx/sqrt(mn(W,oldW)), c=e*sq(g.dx)/8;
       err[0]=err[0]+upper(c*abs(2*(z.M*z.ddM+z.dM*z.dM)));
       err[1]=err[1]+upper(c*abs(2*(z.ddM*z.P+2*z.dM*z.dP+z.M*z.ddP)));
       err[2]=err[2]+upper(c*abs(2*(z.P*z.ddP+z.dP*z.dP)));
       err[3]=err[3]+upper(e*abs(sq(g.d)/(4*z.B*z.B)));
     }
     oldW=W;oldNorm=norm;prev=f;
   }
   for(int j=0;j<5;j++)for(int k=0;k<=j;k++)D[j][k]=approx(Q[j][k]);
   hd=approx(H);
 }
 R eval(const Vector& x)const{
   R y;
   for(int j=0;j<5;j++){R r;for(int k=0;k<=j;k++)r=r+x[k]*Q[j][k];y=y+x[j]*r;}
   return y;
 }
};
struct Proof:Geometry{
 std::vector<Form> forms;
 int boxes=0,spin;
 R H,alpha,scale;
 static constexpr int J=180,HZ=40;
 struct Point{R B,W,Dr,md;};
 Point z[J+1];
 Proof(int spin0):Geometry(spin0),spin(spin0),H(a/(2*(1+d))),alpha(beta+4*pi()),scale(1/(16*sq(pi())*(1-d))){
   for(int i=1;i<=J;i++){
     R v=ex(frac(i,HZ)),B=d*(v-1/v)/2,Dr=sq(1+d*(v+1/v)/2)+a*a;
     z[i]={B,B+2*(v-1)/(v+1),Dr,Dr/B};
   }
   for(int i:{-100,-50,0,20,35,45,55,65,72,78,82,86,90,93,96,98,100}){
     R u=frac(i,100),offset=spin==90?R(0):frac(26,100);
     for(int j:{0,10,20,25,30,35,40,45,50,55,60,65,70,75,80,90,105,130,165,200}){
       if(i<0 && j%20!=0)continue;
       R t=frac(j,100);
       R s=offset+frac(187,100)-frac(53,100)*u;
       forms.emplace_back(*this,u,t,s);
       if(i>=35 && j<=90 && j>=15)forms.emplace_back(*this,u,t,s-frac(28,100));
     }
     if(i>0)forms.emplace_back(*this,u,0,offset+frac(230,100));
   }
 }
 // The reference search is only heuristic. No double enters an inequality.
 int select(R u,R b,R vl,R vh,R h2){
   double x[]={1,approx(u*u),approx(u*b),approx(b*b),approx(vl)},xhi=approx(vh);
   int best=0;double val=1e30,h=approx(h2);
   for(size_t i=0;i<forms.size();i++){
     auto& f=forms[i];double z=h*f.hd;
     for(int j=0;j<5;j++)for(int k=0;k<=j;k++)z+=f.D[j][k]*x[j]*x[k];
     double dt=(xhi+x[4])*f.D[4][4];
     for(int k=0;k<4;k++)dt+=f.D[4][k]*x[k];
     z+=std::max(0.,dt*(xhi-x[4]));
     if(z<val){val=z;best=int(i);}
   }
   return best;
 }
 R gap(R l,R r,R t0,R t1,R n,R c,bool good,bool strip){
   R M=mx(abs(l),abs(r)),h2=1/sq(n);
   R u=(l+r)/2,t=(t0+t1)/2,A=a*t;
   R vh=1-2*u*A+sq(A),vl=good?vh-2*(1-u)*u*(1-c):1-2*u*A;
   const auto& f=forms[select(u,t,vl,vh,h2)];
   R extra=f.err[0]*sq(M)+f.err[1]*M*t1+f.err[2]*sq(t1)+(f.err[3]+f.H)*h2;
   R g=100;
   for(int i=0;i<(strip?3:1);i++)for(int j=0;j<3;j++){
     R ui=(l*(2-i)+r*i)/2,tj=(t0*(2-j)+t1*j)/2;
     R uu=i==1?l*r:sq(ui),tt=j==1?t0*t1:sq(tj),ut=ui*tj;
     R hi=1-2*a*ut+sq(a)*tt,lo=good?hi-2*(ui-uu)*(1-c):1-2*a*ut;
     R L=mx(f.eval({1,uu,ut,tt,hi}),f.eval({1,uu,ut,tt,lo}))+extra;
     R K=(t>H*u?1:-1)*alpha*(tj-H*ui)+(t>O*u?1:-1)*beta*(tj-O*ui);
     g=mn(g,K-mx(4/n,L));
   }
   require(g.finite(),"gap");
   return lower(g);
 }
 std::pair<R,R> barrier(R l,R r,R t0,R t1,R n,R v,bool strip){
    R q0=t0-H*r,q1=t1-H*l, best=q0>0?1/q0:R(-1),rate=0;
    if(q0>frac(13,100))return {best,rate};
    R low=v-1/(4*sq(n));
    if(!(l*a*t1>frac(-12,100) && d*low>2*(1+d)*a*mx(mx(r*q1,l*q0),mx(l*q1,r*q0))))return {best,rate};
    R X=1,Y=0,h=0;
    for(int i=1;i<J;i++){
       const auto &p=z[i],&w=z[i+1];
       R b0=t0*p.W+2*(1+d)*mn(q0/p.B,q0/w.B);
       R b1=t1*w.W+2*(1+d)*mx(q1/p.B,q1/w.B);
       R g=low-sq(mx(abs(b0),abs(b1)));
       if(!(g>0)){
         if(Y>0)break;
         continue;
       }
       R L=p.Dr/w.B, K=g*p.B/w.Dr;
       R k=sqrt(L*K),x=n*k/HZ,s,ch;
       arb_sinh_cosh(s.v,ch.v,x.v,precision);
       R z0=ch*X+L/k*s*Y;
       Y=K/k*s*X+ch*Y; X=z0;
       if(strip)h=h+2*k/HZ*s/ch;
    }
    if(Y>0){
      R den=sq(Y)+4*t1*mn(q0,0);
      if(den>0){
       R b=8*t1/den;
       if(best<0 || best>b){best=b;rate=h;}
      }
    }
    return {best,rate};
 }
 struct Harmonics{
   static constexpr int last=88;
   R B[last+2],S[last+2];
   int m,L;
   Harmonics(int ell,int mm,int spin):m(std::abs(mm)),L(ell){
     if(ell==0)return;
     R x=spin==90?sqrt(R(2))/2:sqrt(R(3))/2;
     for(int j=m+1;j<=last+1;j++)B[j]=sqrt(frac(j*j-m*m,4*j*j-1));
     R P=1/sqrt(R(2));
     for(int i=1;i<=m;i++)P=P*sqrt(frac(2*i+1,2*i)*(1-sq(x)));
     S[m]=P;
     for(int i=m;i<last;i++)S[i+1]=(x*S[i]-(i==m?R(0):B[i]*S[i-1]))/B[i+1];
   }
   R bound(R C,R elo,R initial)const{
     R E=L*(L+1)+C,M=abs(S[L]);
     if(!(E<(L+2)*(L+3) && E<last*(last-1) && 4*C<last*(last-1)-E))return initial;
     R mult=1;
     for(int i=L+2;i<=last;i+=2){
        mult=mult*C*B[i]*B[i-1]/(i*(i+1)-E);M=M+mult*abs(S[i]);
        if(i+2>last || mult<R("1e-18")){
          if(!(4*C<(i+2)*(i+3)-E))continue;
          M=M+10*mult;break;
        }
     }
     mult=1;
     for(int i=L-2;i>=m;i-=2){
       R gap=elo-i*(i+1)-C;if(!(gap>0))return initial;
       mult=mult*C*B[i+2]*B[i+1]/gap;M=M+mult*abs(S[i]);
     }
     return mn(initial,sq(M));
   }
 };
 R angle(R l,R r,R t,R n,R& rate,bool strip){
   R w=l>0?l:r<0?-r:R(0),T=sq(t*a);
   R D=n*sqrt(1-sq(w)+mx(0,T-sq(w)));
   R c=spin==90?sqrt(R(2))/2:sqrt(R(3))/2;
   R base=1/(2*(1-c))+D/sqrt(1-c*c);
   if(w>frac(spin==90?70:49,100)&&T<1){
     R V=c,h=0;
     for(int i=1;i<=32;i++){
       R z=c*(32-i)/32;
       R k=sq(w)-(1-z*z)*(1+T*z*z);
       if(!(k>0))break;
       h=h+sqrt(k)*(V-z)/(1-sq(z));V=z;
     }
     base=mn(base,(1/(2*(1-V))+D/sqrt(1-V*V))*ex(-2*n*h));
     if(strip)rate=2*h;
   }
   return base;
 }
 struct Cost{R J,C;};
 Cost cell(int ell,int m,R l,R r,R t0,R t1,R N,const Harmonics& harm,int depth,bool strip){
   boxes++;
   R q0=t0-H*r,q1=t1-H*l,p0=t0-O*r,p1=t1-O*l;
   R A=a*t1,us=mx(abs(r),abs(l));
   bool good=l>A;
   R c=good?lower(sqrt(1-sq(A/l))):R(0);
   R E=good?mx(0,sq(a*t0)-2*(1-l)*r*(1-c)):R(0);
   R v=1-2*a*mx(t1*r,t0*r)+E;
   auto [B,h]=barrier(l,r,t0,t1,N,v,strip);
   auto split=[&](){
     require(depth>0,"invalid transmission");
     bool U=strip && r-l>2*(t1-t0);
     R mid=U?(l+r)/2:(t0+t1)/2;
     auto left=cell(ell,m,l,U?mid:r,t0,U?t1:mid,N,harm,depth-1,strip);
     auto right=cell(ell,m,U?mid:l,r,U?t0:mid,t1,N,harm,depth-1,strip);
     return Cost{left.J+right.J,left.C+right.C};
   };
   if(!(B>0))return split();
   R g=gap(l,r,t0,t1,N,c,good,strip);
   R q=mx(abs(q0),abs(q1)),p=mx(abs(p0),abs(p1));
   R A0=2*alpha*mx(0,q0),R0=2*beta*mx(0,mx(p0,-p1));
   R ar=0,ang=angle(l,r,t1,N,ar,strip);
   if(!strip && us>frac(15,100))
     ang=harm.bound(sq(A*N),ell*(ell+1)+sq(N)*E,ang);
   R common=B*sq(N)*(2*p+1/(beta*N))*(2*q+1/(alpha*N))*scale*ang*(t1-t0)/2;
   R val=common*(1+ex(-N*R0))*ex(-N*A0),tr=common*(1+ex(-8))*ex(-N*g);
   if(strip){
     R rate=mn(A0,g)+h+ar;
     R ratio=ex(-rate)*sq(sq(1+1/N));
     if(!(ratio<1))return split();
     R k=(1+N*(r-l))/(1-ratio);val=val*k;tr=tr*k;
   }
   if(depth>0 && val+tr>(strip?R("1e-13"):R("1e-11")))return split();
   require(val>0&&tr>0,"cost");
   return {val,tr};
 }
 void run(int ell){
    int start=boxes;
    bool strip=ell==40;
    R N=ell+frac(1,2);
    int parts=strip?50:ell<13?50:20;
    for(int i=strip?-50:-ell;i<=(strip?49:ell);i++){
       R l=strip?frac(i,50):i/N,r=strip?frac(i+1,50):l;
       bool clip=!strip && (ell<=10?((ell-i)%2==0||ell-i==1):i==ell&&ell<=(spin==90?30:20));
       Harmonics harm(strip?0:ell,strip?0:i,spin);
       R v,x;
       for(int j=0;j<2*parts;j++){
          R t0=frac(j,parts),t1=frac(j+1,parts);
          if(clip){
             R W=(20+3*ln(N))/(beta*N);
             if(t0>O*l-W && t1<O*l+W){
                if(t0>frac(4,1000)/N)continue;
                t1=mn(t1,frac(4,1000)/N);
             }
          }
          if(!(t1>t0))continue;
          int depth=strip?9:ell<13?4:ell<20?3:2;
          auto k=cell(ell,i,l,r,t0,t1,N,harm,depth,strip);
          v=v+k.J;x=x+k.C;
       }
       std::cout<<"mode "<<ell<<" "<<i<<" "<<v.canonical(30)<<" "<<x.canonical(30)<<"\n";
    }
    std::cout<<"degree "<<ell<<" "<<boxes-start<<std::endl;
 }
};
int main(int argc,char** argv){
 try{
   int spin,bits,lo,hi;require(argc==2,"job");std::istringstream input(argv[1]);
   require(bool(input>>spin>>bits>>lo>>hi)&&(spin==90||spin==95)&&(bits==384||bits==512)&&lo>=6&&hi<=40,"arguments");
   Precision p(bits); Proof proof(spin);
   std::cout<<"gain "<<spin<<" "<<bits<<" "<<lo<<" "<<hi<<" "<<proof.forms.size()<<std::endl;
   for(int i=lo;i<=hi;i++)proof.run(i);
   std::cout<<"complete "<<proof.boxes<<std::endl;
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
