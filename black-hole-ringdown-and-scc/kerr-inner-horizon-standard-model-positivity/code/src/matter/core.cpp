#include "range.hpp"
#include <memory>
void job(Row r,ostream &o){
 int M=r[2],L=r[3],a=r[0],b=r[1],step=r[10];
 spin2=2-M%2;B m=half(M),l=half(L);
 Param z(B(a)/1000,B(b)/1000),t(B(r[4])/100,B(r[5])/100);
 Fit f(M,L,z.lo,z.hi,t.lo,t.hi,r[6]);
 while(f.E.size()>(M>190?34:M>70?38:M>28?40:46)){f.res=f.res+bound(f.E.back());f.E.pop_back();}
 require(f.res<B(1)/2);
 B prec=decimal("9e-7");
 int mesh=r[9];
 B charge;
 for(int g:{12,24,44,80,120}){
  B sup=-10000;
  for(int i=0;i<g/4;i++)for(int j=0;j<g;j++)
   sup=large(sup,logM(f,z.pt(i,g/4,0),z.pt(i+1,g/4,0),t.pt(j,g,0),t.pt(j+1,g,0),mesh,true));
  charge=upper(2*exp(sup)*f.res);
  if(charge<prec)break;
 }
 o<<f.res.str(4)<<" "<<charge.str(6)<<" ";require(charge<decimal("0.00005"));
 int n=order(f,z,t,true,B(r[7])/10,prec/2,mesh);
 int k=order(f,z,t,false,B(r[8])/10,prec/(4*n),mesh);k+=k%2;
 o<<n<<" "<<k<<" ";require(k*n<95000&&k<500);
 Grid X(n),Y(k);vector<BS> p(k,BS(n));
 B err=prec+charge;
 for(int i=0;i<n;i++){
  BS y(k); B Z=z.c+z.r*X.node(i);
  for(int j=0;j<k;j++)y[j]=trace(f,Z,t.c+t.r*Y.node(j));
  BS v=Y.trans(y);
  for(int j=0;j<k;j++)p[j][i]=v[j];
 }
 Model v{a,b,M,L,r[4],r[5],r[6]};
 for(int j=0;j<k;j++){
  BS d=X.trans(p[j]);
  for(int i=0;i<n;i++){
   if(bound(d[i])<decimal("1e-11"))err=err+bound(d[i]);
   else{
    v.ij.push_back({i,j});v.val.push_back(center(d[i]));err=err+radius(d[i]);
    v.n=max(v.n,i+1);v.h=max(v.h,j+1);
   }
  }
 }
 v.err=upper(err);o<<v.err.str(7)<<" : ";require(v.err<decimal("0.0002"));
 int N=r[11];
 B t0=t.lo,t1=t.hi,dt=(t1-t0)/N;
 auto R=ranges(v,N,a,b,step,12,M<=24?13:9);
 unique_ptr<Angles> table;
 if(M<=90&&L-M<=12)table=make_unique<Angles>(f,M,128,112,false);
 for(int i=a;i<b;i+=step){
  B Z=hull(B(i)/1000,B(i+step)/1000),fac=upper((1+sqr(Z))/(16*sqr(PI()))),loss;
  for(int j=0;j<N;j++){
   B t=hull(t0+j*dt,t0+(j+1)*dt);
   B cost=ucost(l,m,Z,t,R[(i-a)/step][j]);
   if(arb_is_zero(cost.x))continue;
   B c=chrom(Z,t,m),G=thetaCap(l,m,large(0,upper(c)));
   if(table)G=small(G,table->boundG(c));
   if(m>6&&upper(c)<m){
    B C=upper(c)/m,U=(l*(l+1)+sqr(sp()))/sqr(m);
    B P=1-sqr(C),Q=P*9/10,disc=sqr(Q)-4*sqr(sp()*(1+C)/m);
    if(disc>0){
     B z=U-1+2*sqr(sp()*(1+C)/m)/(Q+sqrt(disc));
     G=small(G,2*m*sqrt(z<P/10?z:sqr(z+P/10)/(4*P/10)));
    }
   }
   loss=loss+G*cost;
  }
  B pay=upper(loss*fac*dt*decimal("1e12"));
  require(arb_is_finite(pay.x)&&pay<decimal("1e15")&&!(pay<0));
  o<<" "<<arf_get_si(arb_midref(pay.x),ARF_RND_CEIL);
 }
}
int main(int,char**v){return parallel(v,"",job);}
