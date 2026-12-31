#define main altmain
#include "independent.cpp"
#undef main
B join(B x,B y){B z;arb_union(z.x,x.x,y.x,bits);return z;}
B realD(double t){B z;arb_set_d(z.x,t);return z;}
int setup=(bits=192);
B aperture=decimal(".0046");
Spin centerSpin("0.949211779505");
struct Test{B minP,logM,X;};
Test vertical(B w,B u,int m,B eigen,int N,bool smallonly){
 // Two paths, independently evaluated with enlarged parameter boxes.
 auto a=centerSpin.a,d=centerSpin.d;
 B sigma=(2*w-m*a*u)/d,X=PI()*(sigma+2*w),j=w*d/2,Z0=err(j,j*aperture);
 C W=inflate(C(w),decimal(".000431")*w);
 C S=inflate(C(sigma),decimal(".00501")*bound(sigma)+decimal(".00301")*(w+u));
 C E=C(eigen)+sqr(u)/4+(inflate(C(sqr(a)),decimal(".00078"))-8)*sqr(W);
 B M=PI()*S.real()-2*Z0,mn=10000;
 B step=B(5)/N;
 B k0;
 for(int tau:{1,-1}){
   C k=2*tau*(u-ii(1)*W);
   C f=sqr(S)+4*sqr(W)-fr(15,4)*sqr(u)-ii(8*u)*W,b=4*tau*S*(u+ii(1)*W);
   auto eval=[&](B x,bool taper,bool end){
     B e=exp(-x),c=1/cosh(x),t=tanh(x);
     if(end){c=join(0,c);t=join(t,1);e=join(0,e);}
     C sech=inflate(C(c),aperture*c),th=inflate(C(t),aperture*sqr(c));
     C J=inflate(C(Z0*e),2*aperture*Z0*e);
     C R=E+f*sqr(sech)+b*sech*th+inflate(C(2*sqr(j)),4*aperture*sqr(j))+J*(J-2*k);
     if(end)return R;
     C Z=inflate(C(Z0/e),taper?aperture*Z0/e:zero);
     C P=Z*(Z+2*k)+R;
     return taper?inflate(P,decimal(".0095")*bound(P)+decimal(".0181")*sqr(u)):P;
   };
   C rem=eval(5,false,true);
   B Y=exp(B(5))*Z0,h=lower(k.real());
   if(smallonly)mn=small(mn,lower(rem.real())-sqr(small(h,0)));
   else{
     require(Y+h>0);
     mn=small(mn,lower(rem.real()+Y*(Y+2*h)));
     M=M+(sqr(u)/8+norm(k)/2+bound(rem)/2)/Y;
   }
   auto frame=[&](C p){
     return realD(std::sqrt(max(0.01,hypot(p.real().guess(),p.imag().guess())+sqr(u).guess())));
   };
   B left=frame(eval(0,true,false));require(left>0);
   if(tau==1)k0=left;
   else M=M+bound(log(k0/left))/2;
   for(int i=0;i<N;i++){
     bool tap=(5*i<2*N);
     C P=eval(step*join(i,i+1),tap,false);
     mn=small(mn,lower(P.real()));
     if(!smallonly){
       B right=frame(eval(step*(i+1),tap,false));require(right>0);
       B r=join(left,right);
       M=M+upper(sqrt(upper(sqr(u*(right-left))+sqr(step)*norm(P+sqr(r))))/(2*r));
       left=right;
     }
   }
   if(!smallonly)M=M+bound(log(left/Y))/2-(Y-Z0)-5*k.real();
 }
 return {lower(mn),upper(M),X};
}
int counts[2],deepest;
B pmin,margin;
void check(B x,B y,int m,int l,int range,B e1=0,B e2=0,int depth=0){
 B W=l?join(x,y):B(1),u=l?B(1):join(x,y);
 B e=l?err(sph(l,m,centerSpin.a*(x+y)/2).E,(2+W)*(y-x)):join(e1,e2);
 auto result=vertical(W,u,m,e,depth>5?260:150,range==0);
 auto [p,M,X]=result;
 bool positive=range==0||l==6||(!l&&e1>31)||(l>2&&m>0&&!(x>decimal(".799")));
 bool tiny=l==2&&m==2&&y<decimal(".8001");
 B slack=lower((tiny?B(0):2*X)+(range==3?fr(-1,10):8*u)-M);
 if(p>0){counts[0]++;pmin=small(pmin,p);}
 else if(!positive&&slack>0){counts[1]++;margin=small(margin,slack);}
 else{
   if(depth>17){cerr<<"Unresolved "<<m<<" "<<l<<" "<<x.str()<<" "<<e1.str()<<" "<<p.str()<<" "<<slack.str()<<endl;require(false);}
   if(l||e1>31||(y-x)*30>e2-e1){
     check(x,(x+y)/2,m,l,range,e1,e2,depth+1);
     check((x+y)/2,y,m,l,range,e1,e2,depth+1);
   }else{
     check(x,y,m,l,range,e1,(e1+e2)/2,depth+1);
     check(x,y,m,l,range,(e1+e2)/2,e2,depth+1);
   }
 }
 deepest=max(depth,deepest);
}
B minD=1000;
void den(Panel& p,B m,B r,int lev){
 B rho=1+r+sqrt(r*(2+r));
 B loss=p.X.loss+p.Y.loss+r*(p.X.coeff(rho,true)+p.Y.coeff(rho,true));
 B L=lower(mag(C(p.X.eval(m),p.Y.eval(m)))-loss);
 auto& s=p.row.s;
 B w=p.w+p.r*join(m-r,m+r),K=2*(1+s.d)*w-2*s.a;
 B ratio=(2*PI()/s.d)/(1+large(0,-2*PI()*K/s.d));
 B D=lower(sqr(L)*ratio/(powi(w,5)*(sqr(s.d)+sqr(K))*(4*sqr(s.d)+sqr(K))));
 if(L>0&&D>decimal("1.11")){minD=small(minD,D);return;}
 require(lev<21);den(p,m-r/2,r/2,lev+1);den(p,m+r/2,r/2,lev+1);
}
void pole(){
 for(int i=0;i<25;i++){
   Panel p{Row{centerSpin,2,2},fr(261+22*i,1000),fr(11,1000),0};
   B c=centerSpin.a*p.w,u=5*p.r/3,d=centerSpin.d;
   require(u<fr(5,8)*p.w&&2*(1+d)*u<fr(17,20)*d&&u*(4+2*(c+u))<fr(1,2));
   p.compute();den(p,0,1,0);
 }
 cout<<"SUPER RATIO "<<minD.str(12)<<endl;
}
void contour(){
 auto a=centerSpin.a,d=centerSpin.d;
 for(int m:{2,-2})for(int high:{0,1}){
   int N=high?128:3200;
   B peak=-10000;
   for(int j=0;j<N;j++){
     B r=join(j,j+1)/N,W=high?B(1):12*r,u=high?r/12:B(1),sig=(2*W-m*a*u)/d;
     B b=7*sqr(W)-fr(25,4)*sqr(u)+4*a*W*u+sqr(a*W);
     B G=10000;
     for(int h:{2,3,4,5,6,7,8,10,12,16}){
       B H=h;
       B J=4*d*W*sqrt(upper(sqr(W)+sqr(u)))*H+sqr(d*W)*(h*h-fr(1,2))+
         (sqr(sig)+4*sqr(W)+fr(17,4)*sqr(u))/sqrt(B(h*h-1));
       B t=realD(sqrt(max(.5,max(-b.guess(),b.guess()+J.guess()))));
       require(t>0);
       G=small(G,upper(PI()*(bound(sqr(t)+b)+J+decimal(".011"))/t));
     }
     B Y=PI()*(sig-2*W),absY;arb_abs(absY.x,Y.x);
     peak=large(peak,upper(G-PI()*(sig+2*W)-absY));
   }
   cout<<"TRACE "<<m<<" "<<high<<" "<<peak.str(10)<<endl;
   require(high?peak<fr(-11,2):peak<19);
 }
}
int main(){
 flint_set_num_threads(1);bits=192;
 centerSpin=Spin("0.949211779505");
 aperture=decimal(".0046");
 cout<<"FLINT "<<flint_version<<" prec "<<bits<<endl;
 contour();
 for(int k=0;k<4;k++){
   counts[0]=counts[1]=deepest=0;pmin=margin=10000;
   for(int m:{2,-2}){
     if(!k)for(int j=0;j<64;j++)check(fr(j,256),fr(j+1,256),m,2,0);
     if(k==1)for(int l=2;l<=6;l++)for(int j=10;j<64;j++)check(fr(j,40),fr(j+1,40),m,l,1);
     if(k>1){
       B a=k==2?fr(1,12):B(0),b=k==2?fr(5,8):fr(1,12);int n=k==2?13:4;
       for(int j=0;j<n;j++)for(int e=-2;e<=32;e+=2)
         check(a+(b-a)*j/n,a+(b-a)*(j+1)/n,m,0,k,e,min(e+2,32));
     }
   }
   cout<<"RANGE "<<k<<" pos "<<counts[0]<<" upper "<<counts[1]<<" depth "<<deepest<<" minP "<<pmin.str(10)<<" minSlack "<<margin.str(10)<<endl;
 }
 bits=320; centerSpin=Spin("0.949211779505");pole();
}
