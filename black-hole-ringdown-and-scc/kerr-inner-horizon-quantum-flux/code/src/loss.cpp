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
constexpr int steps=192;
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
    Z M=(D*g.O-g.a)/B,P=D/(B*g.beta);
    Z dM=2*g.O*r-M*C,dP=2*r/g.beta-P*C;
    Z ddM=2*g.O*B-dM*C+M/(sh*sh),ddP=2*B/g.beta-dP*C+P/(sh*sh);
    return {B,M,P,dM,dP,ddM,ddP};
 }
 Form(const Geometry& g,R u,R b,R s){
   R t=u*g.O+b/g.beta, A=g.a*t;
   R v=1-2*u*A+sq(A)-(1-u)*(u-sqrt(mx(0,sq(u)-sq(A))));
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
 int boxes=0;
 Proof(int spin):Geometry(spin){
   for(int i:{15,25,35,45,55,65,70,75,80,83,86,88,90,92,94,96,98,99,100}){
     R u=frac(i,100),s=frac(153+(spin==90?0:spin==95?22:72),100)-frac(38,100)*u;
     for(int j:{-140,-75,-40,-20,-10,0,10,25,50,100}) {
       forms.emplace_back(*this,u,frac(j,100),s);
       if(i>=80 && j>=-40 && j<=25)forms.emplace_back(*this,u,frac(j,100),s-frac(12,100));
     }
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
 R gap(R u0,R u1,R b0,R b1,R n,bool strip){
   ++boxes;
   R B=mx(abs(b0),abs(b1)),M=mx(abs(u0),abs(u1)),h2=1/sq(n);
   R umax=u1, atmax=a*(O*umax+b1/beta);
   bool good=u0>atmax;
   // If atmax/u0 < 1, use a common fractional comparison order.
   R c=good?lower(sqrt(1-sq(atmax/u0))):R(0);
   R u=(u0+u1)/2,b=(b0+b1)/2,A=a*(O*u+b/beta);
   R vh=1-2*u*A+sq(A),vl=good?vh-2*(1-u)*u*(1-c):1-2*u*A;
   const auto& f=forms[select(u,b,vl,vh,h2)];
   R extra=f.err[0]*sq(M)+f.err[1]*M*B+f.err[2]*sq(B)+(f.err[3]+f.H)*h2;
   R g=100;
   for(int i=0;i<(strip?3:1);i++)for(int j=0;j<3;j++){
     R ui=(u0*(2-i)+u1*i)/2,bj=(b0*(2-j)+b1*j)/2;
     R uu=i==1?u0*u1:sq(ui),bb=j==1?b0*b1:sq(bj),ub=ui*bj;
     R prod=a*(O*uu+ub/beta);
     R aa=sq(a)*(sq(O)*uu+2*O*ub/beta+bb/sq(beta));
     R hi=1-2*prod+aa,lo=good?hi-2*(ui-uu)*(1-c):1-2*prod;
     R L=mx(f.eval({1,uu,ub,bb,hi}),f.eval({1,uu,ub,bb,lo}))+extra;
     R y=4*pi()*(O*ui+bj/beta)+bj+abs(bj);
     g=mn(g,y-mx(6/n,L));
   }
   require(g.finite(),"gap");
   return lower(g);
 }
 struct Harmonics{
   static constexpr int last=88;
   R B[last+2],S[last+2];
   int m,L;
   Harmonics(int ell,int mm,int):m(std::abs(mm)),L(ell){
     if(ell==0)return;
     R x=(sqrt(R(6))+sqrt(R(2)))/4;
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
   R c=(sqrt(R(6))+sqrt(R(2)))/4;
   R base=1/(2*(1-c))+D/sqrt(1-c*c);
   if(w>frac(25,100)&&T<1){
     R V=c,h=0;
     for(int i=1;i<=96;i++){
       R z=c*(96-i)/96;
       R k=sq(w)-(1-z*z)*(1+T*z*z);
       if(!(k>0))break;
       h=h+sqrt(k)*(V-z)/(1-sq(z));V=z;
     }
     base=mn(base,(1/(2*(1-V))+D/sqrt(1-V*V))*ex(-2*n*h));
     if(strip)rate=2*h;
   }
   return base;
 }
 static constexpr int stop=88;
 void infinite(){
   R N=stop+frac(1,2);
   require((12+3*ln(N/frac(13,2)))/N<frac(1,4),"narrow window");
   R excess=100;
   for(int i=0;i<100;i++)for(int j=-10;j<10;j++){
     R u0=frac(i,100),u1=frac(i+1,100),b0=frac(j,40),b1=frac(j+1,40);
     if(O*u1+b1/beta<frac(18,100))continue;
     R g=gap(u0,u1,b0,b1,N,true);
     R slack=g-mn(1,frac(26,100)+frac(235,100)*(1-u0));
     if(!(slack>0))std::cerr<<"failed "<<i<<" "<<j<<" "<<slack.str()<<"\n";
     excess=mn(excess,slack);
   }
   require(excess>0,"strip proof");
   R k=frac(9,10),r=k*frac(26,100),s=k*frac(235,100);
   R ratio=(1+1/N)*ex(-r),ratio2=sq(1+1/N)*ex(-k);
   require(ratio<1 && ratio2<1,"ratio");
   R sum=N*ex(-r*N-s/2)/((1-ex(-s))*(1-ratio))+2*sq(N)*ex(-k*N)/(1-ratio2);
   R total=sum*6*frac(101,100)*110/(sq(beta)*16*sq(pi())*(1-d));
   std::cout<<"tail "<<boxes<<" "<<excess.canonical(12)<<" "<<total.canonical(30)<<std::endl;
 }
 void finite(int ell){
   R n=ell+frac(1,2),Y=12+3*ln(n/frac(13,2));
   int start=boxes;require(Y<25,"mesh");
   for(int m=-ell;m<=ell;m++){
     R u=R(m)/n;
     R tot=0;
     int j=ell-m;
     
     if(O*u+Y/(beta*n)<frac(18,100))continue;
     // For each rectangle in y of constant sign, integrate 1+2|y| exactly.
     for(int sign:{-1,1}){
       for(int i=0;i<100;i++){
         R step=(ell<42 && j<=3)?frac(1,4):ell<42?R(1):R(2);
         if(step*i>Y)break;
         R left=step*i,right=mn(Y,left+step);
         R b0=(sign<0?-right:left)/n,b1=(sign<0?-left:right)/n;
         if(O*u+b1/beta<frac(18,100))continue;
         R g=gap(u,u,b0,b1,n,false);
         R loss=ex(-mx(2*left,g*n))*frac(101,100);
         tot=tot+(right-left)*(1+right+left)*loss;
       }
     }
     R F=tot/(sq(beta)*16*sq(pi())*(1-d));
     R rate=0,t1=(O*m+Y/beta)/n;
     R D=angle(u,u,t1,n,rate,false);
     if(ell<40){Harmonics harm(ell,m,99);D=harm.bound(sq(a*t1*n),ell*(ell+1),D);}
     std::cout<<"mode "<<ell<<" "<<m<<" "<<F.canonical(32)<<" "<<D.canonical(15)<<"\n";
   }
   std::cout<<"degree "<<ell<<" "<<boxes-start<<std::endl;
 }
};
int main(int argc,char** argv){
 try{
   int spin,bits,lo,hi;require(argc==2,"job");std::istringstream input(argv[1]);
   require(bool(input>>spin>>bits>>lo>>hi)&&(spin==90||spin==95||spin==99)&&(bits==384||bits==512)&&lo>=6&&hi<=88,"arguments");
   Precision p(bits); Proof proof(spin);
   std::cout<<"trace "<<spin<<" "<<bits<<" "<<lo<<" "<<hi<<" "<<proof.forms.size()<<std::endl;
   require(proof.beta>8 && 4*pi()*frac(18,100)*frac(13,2)>14 && sq(1+ex(-R(6)))/(1-ex(-R(14)))<frac(101,100),"constants");
   if(hi==88)proof.infinite();
   for(int l=lo;l<=hi;l++)if(l<88)proof.finite(l);
   std::cout<<"complete "<<proof.boxes<<std::endl;
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
