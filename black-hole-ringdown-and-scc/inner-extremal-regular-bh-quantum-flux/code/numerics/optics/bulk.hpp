#pragma once
#include "scatter.hpp"
// Direct propagation over a long but finite strip. Start with both columns
// of I at 17/16. Contractive error estimate for Y/r in Euclidean norm.
void strip_point(int power10,int milli){
 Ball b=pow(Ball(10),power10),u=Ball(milli)/1000,w=u/sqrt(log(b)),R=sqrt(b/w);
 Ball start=Ball(17)/16,x=start,stop=mid(8*R);
 must(7*R<stop && stop<b && 69*w/stop<2*sq(stop/R),"strip scales");
 Ball f[2]={1,0},g[2]={0,1},err[2]={0,0};
 int steps=0;
 while(!arb_equal(x.x,stop.x)){
  Ball gap=1-1/x,H=1/gap;
  Ball alpha=w*(H+sq(H)+(1+4/b)*pow(H,3)+sq(x)/b)/(1-x/b);
  Ball y=mid(min(stop,x*(1+min(gap/6,1/(1+alpha)))));
  Ball v=(y-x)/x;
  must(0<v && ++steps<10000,"geometric grid");
  Poly r={1,v},l={gap,v},s={1-x/b,-x*v/b},l3=l*l*l;
  Poly D=r*s*l3,F=Poly{2*v}*s*l3;
  Poly terms[]={r*l*l,r*r*l,Poly{1+4/b}*r*r*r,Poly{sq(x)/b}*r*r*l3};
  Poly G;
  for(auto& h:terms)for(int j=0;j<=5;j++)G[j]=G[j]+w*v*h[j];
  Ball floor=pow(gap,3)*(1-y/b);
  for(int col=0;col<2;col++){
   const int N=36;
   Ball a[N+1],c[N+1];
   a[0]=f[col];c[0]=g[col];
   Ball defect=0;
   for(int j=0;j<=N+5;j++){
    Ball p=0,q=0;
    for(int i=max(0,j-N);i<=min(5,j);i++){
     int n=j-i;
     p=p-G[i]*c[n];q=q+G[i]*a[n]-F[i]*c[n];
     if(i && n<N){
      p=p-(n+1)*D[i]*a[n+1];q=q-(n+1)*D[i]*c[n+1];
     }
    }
    if(j<N){
     a[j+1]=p/((j+1)*D[0]);c[j+1]=q/((j+1)*D[0]);
     f[col]=f[col]+a[j+1];g[col]=g[col]+c[j+1];
    }else defect=defect+(abs(p)+abs(q))/(j+1);
   }
   err[col]=up(err[col]+rad(f[col])+rad(g[col])+defect/floor);
   f[col]=mid(f[col]);g[col]=mid(g[col]);
  }
  x=y;
 }
 Ball fro=0;
 for(int k=0;k<2;k++){
  must(err[k]<dec("1e-10"),"radial defect");
  fro=fro+sq(widen(f[k],err[k]))+sq(widen(g[k],err[k]));
 }
 // Restore Y and use both norm directions for discarded end segments.
 Ball exitK=sq(R/stop),loss=(1+exitK)/(1-exitK);
 // The transfer for Y, given identity data at start for Y/r,
  // is stop/start times the computed matrix. Prefix cost is separate.
  Ball base=fro*sq(stop/(R*start))/4;
 Ball lower=base/(sq(start)*loss)-1/(2*sq(R)),upper=base*sq(start)*loss-1/(2*sq(R));
 Ball lim=exp(-9*sq(u)/2)/pi();
 must(dec("0.00033")<lower && lower<upper && upper<1,"profile point");
 cout<<"STRIP "<<bits<<" "<<power10<<" "<<milli<<" "<<steps<<" "<<box(lower,15)<<" "<<box(upper,15)<<" "<<box(lim,15)<<endl;
}
