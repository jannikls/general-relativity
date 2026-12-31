// Simultaneous Maxwell/Weyl lower rates. m in this file denotes reciprocal M.
#include "ctr.hpp"
using namespace std;
A density(A rho,A t,A m,A H,A k,A arg,bool full){
 Z f,fp,ib;
 if(!full){
   Z w(arg,H),v=w*k,s=sinc(v),Z0=w*w*s*s/2;
   ib=1/(w*sinc(v*2));f=(t+rho*Z0+Z0*Z0)*ib;
   fp=rho+2*Z0-ccos(v*2)*ib*f;
 }else{
   Z v(pi()*arg/2,k*H),s;acb_sin(s.a,v.a,prec);
   Z s2=s*s,sn;acb_sin(sn.a,(2*v).a,prec);Z isc=1/sn;ib=2*k*isc;
   f=(k*t+rho*s2/(2*k)+s2*s2/(4*square(k)*k))*2*isc;fp=rho+s2/square(k)-ccos(2*v)*ib*f;
 }
 A F=f.re(),G=f.im(),L=1+norm2(f),D=(fp*conj(f)).re(),d=2*square(G)/L;
 if(!(up(d)<2))d=hull(0,2);
 A b2=3<low(L)?L-d:(sq(1+square(F))+2*square(F)*square(G)+square(square(G)))/L;
 if(!(0<b2))b2=hull(q(4,5),up(L));
 A m2=square(m);
 Z g0=-(hull(0,3)*m2)*(ib*ib)/4;
 A v=m2*square(D*(1+d/L)-2*G*fp.im()/L)/b2;
 A fee=4*m2*norm2(fp)+v;
 // Cauchy over the two signs cancels the cross term involving g1.
 A r;
 if(0<G)r=low((G*(1+g0.re())-F*g0.im()-(norm2(d+g0)+fee)/(4*G))/b2);
 if(!(1<G)){
   A exact=low(2*G-sqrt(up((norm2(Z(2*G*G-d,-2*F*G)-g0)+fee)/b2)));
   r=0<G?hi(exact,r):exact;
 }
 return r;
}
const int ke[]={0,10,12,14,16,19,22,26,30,35,41,48,56,65,76,89,104,121,141,164,190,220,250,285,320,360,400,450,500,550,600,660,730,810,900,1000};
const int me[]={0,15,45,75,105,135,170,205,245,290,345,410};
const int te[]={-115,-75,-45,-20,5,30,55,85,120,170,230,300,370,440};
constexpr int nk=size(ke)-1,nm=size(me)-1,nv=size(te)-1;
int main(int argc,char**argv){
 init(argc,argv);check(nt<=2,"threads");
 vector<string> out(nk*nm*nv);
 parallel(out.size(),[&](int id){
  int i=id/(nm*nv),j=id/nv%nm,h=id%nv;
  if(i!=0)return;if(id%(nm*nv)==0)fprintf(stderr,"row %d\n",i);
  A ka=q(ke[i],1000),kb=q(ke[i+1],1000),ma=q(me[j],1000),mb=q(me[j+1],1000);
  A ta=q(te[h],1000),tb=q(te[h+1],1000),am=q(325,1000)*mb;
  A rlo;
  rlo=ta<0?A(0):low(4*sq(ka)*(q(85,100)*ta-am)); if(rlo<0)rlo=0;
  A rhi=up(4*sq(kb)*(hi(tb,0)+am));
  bool skip=i==0&&245<me[j+1]; // unverified remote x tail, thermal only
  if(i){
   A mx=up(q(35,100)/(4*sq(ka)));
   if(mx<rhi)rhi=mx;
   A tmax=up((mx/(4*sq(ka))+am)/q(85,100));
   if(tmax<tb)tb=tmax;
  }
  bool empty=(tb<ta||rhi<rlo||tb< -am/q(85,100));
  int height=ke[i]>=810?60:ke[i]>=600?65:te[h]>=170?85:te[h]>=55?78:70;
  A worst=1000;
  if(!empty&&!skip){
   A rho=hull(rlo,rhi),t=hull(ta,tb),m=hull(ma,mb),H=q(height,100);
   int nsub=kb<q(1,10)?(i==0?1:3):kb<q(17,100)?3:kb<q(25,100)?7:kb<q(33,100)?12:16;
   for(int a=0;a<nsub;a++){
    A k=hull(ka+(kb-ka)*a/nsub,ka+(kb-ka)*(a+1)/nsub),z=0;
    if(ke[i+1]<=320){
     const int n=80;
     for(int l=0;l<4*n;l++)z=z+density(rho,t,m,H,k,slab(l,n),false)/n;
     if(i){
      // Start before the boundary. All possibly overlapping panels lose positive credit.
      A left=low(8*k/pi()),right=up(8*k/pi()),sum=0;
      while(left<1){
       A next=low(left+q(1,100)*(left<q(1,2)?left:1-left)+k/200);
       if(1<next)next=1;
       check(left<next,"progress");
       A add=density(rho,t,m,H,k,hull(left,next),true)*(next-left);
       if(!(right<left)&&0<add)add=0;
       sum=sum+add;left=next;
      }
      z=z+sum*pi()/(2*k);
     }
    }else{
     const int n=300;
     for(int l=0;l<n;l++)z=z+density(rho,t,m,H,k,slab(l,n),true);
     z=z*pi()/(2*k*n);
    }
    A r=low(z+pi()*t);if(!arb_is_finite(r.a)){fprintf(stderr,"unusable %d %d %d %d\n",i,j,h,a);skip=true;break;}
    if(r<worst)worst=r;
   }
  }
  if(worst< -100)skip=true;int rate=skip?-100000000:empty?99000000:arf_get_si(arb_midref(low(worst*1000000).a),ARF_RND_FLOOR);
  check(skip||empty||!(worst*1000000<rate),"rounding");
  char buf[192];snprintf(buf,sizeof buf,"%d %d %d %d %d %d %d %d",ke[i],ke[i+1],me[j],me[j+1],te[h],te[h+1],rate,height);out[id]=buf;
 });
 for(auto &s:out)if(s.size())puts(s.c_str());
}
