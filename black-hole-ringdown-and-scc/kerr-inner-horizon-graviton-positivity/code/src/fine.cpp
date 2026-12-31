#include "normalized.hpp"
#include "unscaled.hpp"
B eLow(int m,int last,int k,B high,B low){
 B L=1000;
 for(int i=m;i<=last;){
  B b=lower(energy(i,i+k,i*high))-i*i;
  int width=k<=1?last-i+1:i<45?2:i<100?4:i<200?8:i<440?16:32;
  if(!(high<1&&2*i*(1-high)>6))width=1;
  for(int j=i;j<min(i+width,last+1);j++){
   B dec=j==i?B():8*(j-i)*(1+high)/((j+i)*(1-high));
   L=small(L,1+(b-dec-4*j*(high-low))/(j*j));
  }
  i+=width;
 }
 return lower(L);
}
void job(Row row,ostream&out){
 int a=row[0],b=row[1],m=row[2],end=row[3],k=row[4],K=row[5],n=row[6],N=row[7];
 B z0=B(a)/1000000,z1=B(b)/1000000,Z=hull(z0,z1),u=B(1)/m,v=end?B(1)/end:B(0);
 Kerr A(z0),B1(z1);
 B zonal[6];B loss,worst=-100,lambda=1000;int cells=0,scaled=0,ng=0;
 for(int j=-n;j<n;j++){
  B span=B(row[8])/100;
  B y0=span*j*u/n,y1=span*(j+1)*u/n,y=hull(y0,y1);
  B X=lower(PI()*Z*(2+Z*y));require(X>0);
  B w=Z/2+(sqr(Z)-1)*y/4,W=upper(w),w0=lower(w);require(w0>0);
  B c=(1-1/(1+sqr(Z)))+Z*(B(1)/2-1/(1+sqr(Z)))*y;
  B Cmax=upper(c),Cmin=lower(c);require(Cmin>0);
  B V=sqr(Cmax)+4*u*Cmax;
  B L=1000,H=196+4*sqr(u),extra=-100;
  bool jac=1-Cmax>4*u;
  B root=0,sub=0;
  if(jac){
   B P=1-sqr(Cmax);
   root=sqrt((P+sqrt(sqr(P)-16*sqr(u)*sqr(1+Cmax)))/2);
   sub=4*sqr((1+Cmax)*u/root);
   auto low=[&](int h){return 1-sub+h*(h+1)*sqr(v)+(2*h+1)*v*root;};
   L=low(k);extra=low(k+2);
  }
  if(end && (m<=440||!jac||row[9])){
   B U=eLow(m,end,k,Cmax,Cmin);
   L=jac?large(L,U):U;
   if(K<0&&m<=240)extra=large(extra,eLow(m,end,k+2,Cmax,Cmin));
  }else require(jac);
  if(K>=0){
   H=sqr(1+K*u)+(1+K*u)*u+4*sqr(u);
   if(K==0)H=small(H,1+u-sqr(Cmin)*v/(2+3*u));
   if(end&&2*m*(1-Cmin)>6&&K<=6){
    B top=upper(energy(end,end+K,end*Cmin))-end*end;
    B dec=8*(end-m)*(1+Cmin)/((end+m)*(1-Cmin));
    H=small(H,1+large(0,top+dec+4*end*(Cmax-Cmin))*sqr(u));
   }else if(m<200||!jac){
    B test=-100;
    for(int i=m;i<=end;i++)test=large(test,(upper(energy(i,i+K,i*Cmin))+4*i*(Cmax-Cmin))/(i*i));
    H=small(H,test);
   }
  }
  H=upper(H);L=lower(L);require(L<H);
  B T=large(bound(y0),bound(y1));
  B fac=(y1-y0)*(2*T*m/(-expm1(-2*PI()*T*m)))*m*m/(2*(1-exp(-2*m*X)))*(1+sqr(z1))/(16*sqr(PI()));
  B tau=y/w,t0=j==0?B():lower(tau),t1=j==-1?B():upper(tau);
  require((!(t0<0)&&!(t1<0))||(!(t0>0)&&!(t1>0)));
  B shift=sqr(c-1);
  for(B z=L;z<H;){
   B dz=large(B(8)/1000,(z-1)*B(52)/100);
   if(z<B(103)/100&&m>120)dz=large(B(5)/10000,(z-1)*B(40)/100);
   B next=upper(z+dz);if(!(next<H))next=H;
   int size=z>B(3)?112:z>B(7)/4?144:z>B(5)/4?208:z>B(11)/10?288:z>B(26)/25?min(432,N):N;
   bool use=(m>=row[10]&&w0>B(3)/4&&z<B(3));
   B lam,R,ql,qh;
   auto calc=[&](int size){
    if(!use)return sharp(z0,z1,y0,y1,z,next,v,u,size);
    ql=lower((z-1+shift)/sqr(w));qh=upper((next-1+shift)/sqr(w));
    int h=10*int(.5+100*(1.68/z1.guess()+clamp(y.guess(),-.4,.4)*.36+min(.60,max(0.,((z.guess()+next.guess())/2-1)*.52))));
    auto attempt=[&](int hh){return rate(A.d,B1.d,t0,t1,ql,qh,v/W,u/w0,hh,size,true);};
    R=attempt(h);
    if(m>=30&&z<B(6)/5&&m*w0*R> -15){
     R=small(R,attempt(h+70));
     if(m*w0*R> -14)R=small(R,attempt(h-60));
     if(m*w0*R> -12)R=small(R,attempt(h+130));
    }
    return upper(R*w);
   };
   B cool=-2*PI()*(j>=0?y0:-y1);
   B cost=small(cool,calc(size));
   for(int it=0;it<4&&cost*m> -23 && next-z>B(12)/1000;it++){
    next=upper((z+next)/2);
    cost=small(cool,calc(max(size,min(N,384))));
   }
   if(use){
    scaled++;
    if(ql>0&&R<0){
     B cube;arb_root_ui(cube.x,sqr(qh).x,3,bits);
     lambda=small(lambda,-R/cube);ng++;
    }
   }
   B h=small(B(14),sqrt(next+V));
   B cnt=K>=0?B(K-k+1)*u:!end?B(13):large(0,h-1+(1-k)*v);
   if(end&&K<0&&next<extra)cnt=small(cnt,2*u);
   if(jac&&K<0){
    B cut=(next-1+sub)/(2*root);
    cnt=small(cnt,large(0,cut+(k? (B(1)/2-k)*v:u/2)));
   }
   B G=(sqr(h)+V)/(1-2*u);
   if(Cmax<1){
    B D=next-1+4*(1+Cmax)/(1-Cmax)*sqr(u);
    if(D>0)G=small(G,2*sqrt(D*(next+V))/(1-2*u));
   }
   B U=sqr(1-2*u),cc=sqr(Cmax);
   B quad=U-4*u*Cmax-sqr(large(0,cc-U))/(4*U);
   B D=upper(next-quad);
   if(Cmax<1)D=small(D,upper(next-1+4*(1+Cmax)/(1-Cmax)*sqr(u)));
   B W=next+V;
   if(D>0&&W*W>4*cc*U){
    B Ia=(W+sqrt(W*W-4*cc*U))/(2*U);
    G=small(G,2*sqrt(D*Ia));
   }
   B coeff=fac*cnt*m,rate=upper(cost);
   require(row.size()==11);
   B p=exp(rate),q=exp(small(cool,-X+cool/2));
   B total; if(!end){
    require(p*powi(1+u,4)<1&&q*powi(1+u,4)<1);
    total=(powi(p,m)/(1-p*powi(1+u,4))+powi(q,m)/(1-q*powi(1+u,4)));
   }else{

    B ratio=powi(1+u,4)*large(p,q);
    if(ratio<B(4)/5)total=(powi(p,m)+powi(q,m))/(1-ratio);
    else for(int i=m;i<=end;i++)total=total+powi(i*u,4)*(powi(p,i)+powi(q,i));

   }
   B term=coeff*total;loss=loss+term*G;
   if(m>=150&&K>=0){
    for(int idx=0;idx<6;idx++){
     B X=B(12+6*idx)/100;
     B slope=1-cc+cc*sqr(X)-4*u*(1+Cmax)/X;
     B g=G;
     if(Cmax<1&&slope>0){
      B delta=upper(next-1+4*(1+Cmax)/(1-Cmax)*sqr(u));
      if(delta>0)g=small(g,delta/(X*sqrt(slope)));
     }
     zonal[idx]=zonal[idx]+term*g;
    }
   }
   worst=large(worst,cost);z=next;cells++;
  }
 }
 out<<upper(loss).str(10)<<" "<<upper(worst).str(8)<<" "<<cells<<" "<<scaled<<" "<<ng<<" "<<lower(lambda).str(7);
 if(m>=150&&K>=0)for(B&q:zonal)out<<" "<<upper(q).str(10);
}
int main(int,char**v){return parallel(v,v[3],job);}
