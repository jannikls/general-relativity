#include "loss.hpp"
// The Whittaker comparison used only for s<=1 and beta>3/2.
B sharpCap(B l,B m,B c){
 B G=thetaCap(l,m,c);
 B w=c<sp()?spin2*c:sqr(c+sp())/2;
 B j=large(absolute(m),sp()),gap=j<l?2*l:2*l+2;
 if(w<gap*B(3)/4){
  // sum (j+1/2)/(D_j-D_l)^2 <= pi^2/(12(l+1/2)).
  B h=l+half(1);
  G=small(G,sqr(sqrt(h)+w*PI()/sqrt(12*h)/(1-w/gap)));
 }
 return upper(G);
}
struct Context{
 B Z,z0,z1,a,d,h,J;
 Context(int i,int j):Z(hull(B(i)/1000,B(j)/1000)),z0(B(i)/1000),z1(B(j)/1000),a(2*z0/(1+sqr(z0))),d(1-2/(1+sqr(z1))),h((sqr(Z)-1)/4),J((1+sqr(z1))/(16*sqr(PI()))){}
 B panel(B m,B l,B x,B y,int side){
  B t=hull(x,y),W;
  if(side==0){
   W=h*t;t=t-m*2*Z/(sqr(Z)-1);
  }else{
   if(side<0)t=-t;
   W=m*Z/2+h*t;
  }
  B X=upper(PI()*(4*W+t)),w=upper(W);
  if(w<0||(spin2==2&&X<0))return 0;
  B L=large(0,lower(absolute(t))),H=bound(t),c=a*w;
  B th=thermal(L,H),cost=th;
  B b2=sqr(l+half(1))-2*sqr(sp())-spin2*c-(15+sqr(a))*sqr(w)/2;
  if(b2>B(9)/4&&w>0){
   B b=sqrt(lower(b2)),D=d*w;
   B M=lower(sqrt(1-1/sqr(b))*(2*b-1)/(2*b+1)*exp(PI()*lower(2*W+t)-D+2*b*(log(4*b/D)-1)));
   if(M>1){
    B E=exp(2*X);
    cost=small(cost,th*(E+(spin2==1?1:-1))/(E+M));
    if(spin2==1&&M>2)cost=small(cost,4*H/sqrt(M-1));
    if(spin2==2){
     B u=1/(1+M),U=L>0?L/sinh(PI()*L):1/PI();
     cost=small(cost,u*H*coth(PI()*H)+sqrt(u)*U);
    }
   }
  }
  return upper(J*cost*(y-x)*(l<8?sharpCap(l,m,c):thetaCap(l,m,c)));
 }
 B adapt(B m,B l,B x,B y,int side,int n){
  B fee=panel(m,l,x,y,side);
  if(!n||fee<decimal("2e-12"))return fee;
  return adapt(m,l,x,(x+y)/2,side,n-1)+adapt(m,l,(x+y)/2,y,side,n-1);
 }
};
void job(Row r,ostream&o){
 spin2=r[0];Context k(r[1],r[2]);
 B zero,neg,pos,edge,outer;
 for(int L=r[3]+spin2;L<r[4]+spin2&&L<2000;L+=2){
  B l=half(L);
  for(int M=spin2-2;M>=-L;M-=2){
   B m=half(M);
   if(-m*2*k.Z/(sqr(k.Z)-1)>14)break;
   B q=k.adapt(m,l,0,14,0,L<32?11:7);
   if(M==0)zero=zero+q;else neg=neg+q;
  }
  for(int M=spin2;M<=L;M+=2){
   B m=half(M);
   if(M>12&&L<10*M)break;
   if(M<=12&&(L-M)/2<=r[5+M-1]){
    int cut=r[17+M-1];
    if(cut<290)edge=edge+k.adapt(m,l,B(cut)/100,14,-1,9);
    continue;
   }
   for(int sign:{-1,1}){
    B pay=k.adapt(m,l,0,14,sign,L<130?10:6);
    if(M<=12)pos=pos+pay;else outer=outer+pay;
   }
  }
 }
 for(B t:{zero,neg,pos,edge,outer})o<<" "<<upper(t).str(10);
}
int main(int,char**v){return parallel(v,"",job);}
