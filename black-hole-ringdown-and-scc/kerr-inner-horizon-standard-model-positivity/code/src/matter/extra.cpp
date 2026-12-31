#include "normalized.hpp"
void job(Row r,ostream&o){
 int a=r[0],b=r[1],M=r[2],F=r[3],k=r[4],K=r[5],n=r[6],N=r[7];
 spin2=2-M%2;
 B s=sp(),m=half(M),u=1/m,v=F?1/half(F):B(0);
 B z0=B(a)/1000,z1=B(b)/1000,Z=hull(z0,z1),J=(1+sqr(z1))/(16*sqr(PI()));
 B loss,worst=-100,span=B(r[8])/10;int steps=0;
 for(int j=-n;j<n;j++){
  B y0=span*j*u/n,y1=span*(j+1)*u/n,y=hull(y0,y1);
  B X=lower(PI()*Z*(2+Z*y));require(X>0);
  B panel;
  B c=(1-1/(1+sqr(Z)))+Z*(B(1)/2-1/(1+sqr(Z)))*y;
  B Cmax=upper(c),Cmin=lower(c);require(Cmin>0);
  B top=K<0?B(10):1+K*u;
  B H=sqr(top)+top*u+sqr(s*u),L;
  B root; bool jac=false;
  // Upper grid in c/m. Cache the exact ball inertia results on each worker.
  if(K==0){
   // Rayleigh quotient on the first spherical basis vector.
   B ratio=(1-sqr(s*u))/((1+u)*(2+3*u));
   H=small(H,1+u-sqr(Cmin)*v*ratio);
  }
  B second=-100;
  if(F && (M<=460 || Cmax+spin2*u>B(99)/100)){
   L=100; second=100;
   int gridM=M<42?96:M<100?160:384;
   int ix=int(Cmax.guess()*gridM)+1;
   B ce=B(ix)/gridM;require(ce>Cmax);
   thread_local map<array<int,4>,B> memo;
   auto floorE=[&](int i,int j){
    auto key=array<int,4>{i,j,gridM,ix};auto it=memo.find(key);
    if(it==memo.end()){
     B p=half(i)*ce;
     it=memo.emplace(key,lower(energy(i,j,p))).first;
    }
    return (it->second-sqr(s)*(ce-Cmin)/(ce+Cmin))/sqr(half(i));
   };
   for(int i=M;i<=F;i+=2){
    L=small(L,floorE(i,k));
    if(K<0&&k<8)second=small(second,floorE(i,k+1));
   }
   if(k>=8)second=-100;
  }else{
   require(Cmax+spin2*u<1);
   B P=1-sqr(Cmax);
   jac=true;root=sqrt((P+sqrt(sqr(P)-4*sqr(s*u*(1+Cmax))))/2);
   L=1+sqr(s*v)-sqr(s*u*(1+Cmax)/root)+k*(k+1)*sqr(v)+(2*k+1)*v*root;
  }
  L=lower(L);H=upper(H);require(L<H);
  B T=large(bound(y0),bound(y1));
  vector<pair<B,B>> fixed;B z=L;while(z<H){
   B dz=large(M>180?B(10)/10000:B(10)/1000,(z-1)*B(42)/100);
   B next=upper(z+dz);if(!(next<H))next=H;
   B rate;
   for(int i=0;;i++){
    int size=z<B(11)/10?N:z<B(13)/10?min(400,N):z<B(2)?220:136;
    B w=Z/2+(sqr(Z)-1)*y/4;
    if(M>=110&&w>B(3)/4&&z<B(3)){
     B tau=y/w,t0=j==0?B():lower(tau),t1=j==-1?B():upper(tau);
     B shift=sqr(c-1),ql=lower((z-1+shift)/sqr(w)),qh=upper((next-1+shift)/sqr(w));
     int h=20*int(.5+50*(1.68/z1.guess()+clamp(y.guess(),-.4,.4)*.36+min(.60,max(0.,((z.guess()+next.guess())/2-1)*.52))));
     auto att=[&](int hh){return upper(w*::rate(Kerr(z0).d,Kerr(z1).d,t0,t1,ql,qh,lower(v/w),upper(u/w),hh,size,true));};
     rate=att(h);if(rate*m> -14&&M>250){rate=small(rate,att(h+80));if(rate*m> -14)rate=small(rate,att(h-60));}
    }else rate=sharp(z0,z1,y0,y1,z,next,v,u,size);
    if(i>=4||rate*m< -24||next-z<decimal("0.0101"))break;
    next=upper((z+next)/2);
   }
   worst=large(worst,rate);steps++;
   B h=small(top,sqrt(next+sqr(Cmax)+spin2*u*Cmax));
   B cnt=K<0?large(0,h-1+(k>0?(1-k)*v:u)):B(K-k+1)*u;
   if(K<0&&next<second)cnt=small(cnt,u);
   if(jac&&K<0){
    B j=next-1-sqr(s*v)+sqr(s*u*(1+Cmax)/root);
    cnt=small(cnt,large(0,sqrt(sqr(root)+large(0,j))-root+(k>0?(1-k)*v:u)));
   }
   B U=small(next,sqr(h)+h*u+sqr(s*u)),G=(U+sqr(Cmax)+spin2*u*Cmax)/(1-s*u);
   if(Cmax<1){
    B P=1-sqr(Cmax),Q=P*9/10,disc=sqr(Q)-4*sqr(s*(1+Cmax)*u);
    if(disc>0){
     B b=2*sqr(s*(1+Cmax)*u)/(Q+sqrt(disc));
     B z=U-1+b;
     if(z>0){
      B j=z<P/10?z:sqr(z+P/10)/(4*P/10);
      G=small(G,2*sqrt(j));
     }
    }
   }
   B coef=(y1-y0)*G*cnt*(spin2==1?2*T*m:2*T*m/(-expm1(-2*PI()*T*m)))*powi(m,3)*J/(2*(1-exp(-2*m*X)));
   
   B r0=upper(large(rate,-X)),ratio=powi(1+u,K>=0?3:4)*exp(r0);
   B term=coef*(exp(rate*m)+2*exp(-X*m));
   if(K>=0)fixed.push_back({upper(G),upper(rate)});
   else if(!F){require(ratio<1);panel=panel+term/(1-ratio);}
   else{
    int cntm=1+(F-M)/2;
    B block;
    if(ratio<B(4)/5)block=term*(1-powi(ratio,cntm))/(1-ratio);
    else for(int i=0;i<cntm;i++)block=block+term*powi(1+i*u,K>=0?3:4)*exp(i*r0);
    panel=panel+block;
   }
   require(z<next);z=next;
  }
  require(arb_equal(z.x,H.x));
  if(F){
   if(K>=0){
    require(K==k);
    for(int i=M;i<=F;i+=2){
     B x=half(i),cost,q=2*exp(-X*x),p=T*x;
     for(auto& d:fixed)cost=large(cost,d.first*(exp(x*d.second)+q));
     B heat=spin2==1?p:p/(-expm1(-2*PI()*p));
     panel=panel+J*sqr(x)*(y1-y0)*heat*cost/(-expm1(-2*X*x));
    }
   }
   B Y=small(lower(absolute(y0)),lower(absolute(y1)));
   if(Y*m>1){
    B G=(sqr(top)+top*u+sqr(Cmax)+spin2*u*Cmax)/(1-s*u);
    B tail;
    for(int i=M;i<=F;i+=2){
     B x=half(i);
     tail=tail+(K<0?9*x:B(K-k+1))*G*x*J*x*(y1-y0)*Y*x/expm1(2*PI()*Y*x);
    }
    panel=small(panel,tail);
   }
  }
  loss=loss+panel;
 }
 o<<upper(loss).str(10)<<" "<<upper(worst).str(8)<<" "<<steps;
}
int main(int,char**v){return parallel(v,"",job);}
