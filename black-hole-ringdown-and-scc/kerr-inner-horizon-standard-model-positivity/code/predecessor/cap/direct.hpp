#pragma once
// The same Laurent bound for complex parameters, now on the scaled trace U.
C rect(int i,int n,B lambda,B center0,B rad){
 B a=rad*(lambda+1/lambda)/2,b=rad*(lambda-1/lambda)/2;
 return C(center0+a*hull(rat(2*i-n,n),rat(2*i+2-n,n)),hull(-b,b));
}
B logBound(Fit& f,int space){
 B worst=-100000;
 for(int i=0;i<6;i++)for(int j=0;j<8;j++){
  C z=rect(i,6,space==1?4:1,rat(51,50),rat(1,50)),t=rect(j,8,space==2?3:1,0,3);
  require(z.real()>0);
  C w=z*f.m/2+(sqr(z)-1)*t/4,d=1-2/(1+sqr(z)),c=2*z*w/(1+sqr(z));
  B e;
  if(space){
   C u=(c-f.c0)/f.rc;
   B b=upper(large(1,(bound(u-1)+bound(u+1))/2));
   B R=upper(b+sqrt(large(0,sq(b)-1)));
   for(int a=int(f.E.size())-1;a>0;a--)e=(e+bound(f.E[a]))*R;
  }else{
   e=1;for(int a=1;a<int(f.E.size());a++)e=e+bound(f.E[a]);
  }
  C A=7*sqr(w)-f.E[0]-rat(1,4)+sqr(d*w)/2;
  B var=variance(bound(w),bound(d),sp(),1,bound(t),bound(4*w+t),true);
  B G=2*PI()*sqrt((sqrt(sq(bound(A)+e)+var)+upper(A.real())+e)/2);
  B v=upper(G-4*PI()*w.real()+log(2));
  require(arb_is_finite(v.x));
  worst=large(worst,v);
 }
 return worst;
}
int order(B logM,B lambda,B budget){
 for(int n=8;n<=160;n+=2)
  if(4*exp(logM)*lambda/(lambda-1)<budget*powi(lambda,n))return n;
 throw runtime_error("order "+logM.str());
}
B sector(int M){
 spin2=2-M%2;Mode mode(M,M);
 Fit f(M,M,1,rat(26,25),-3,3,28);
 while(f.E.size()>13){f.res=f.res+bound(f.E.back());f.E.pop_back();}
 require(f.res<rat(1,2));
 B tol=decimal("1e-8"),charge=upper(2*exp(logBound(f,0))*f.res);
 int n=order(logBound(f,1),4,tol/2),k=order(logBound(f,2),3,tol/(4*n));
 Grid X(n),Y(k);vector<BS> p(k,BS(n));
 for(int i=0;i<n;i++){
  BS y(k);B z=rat(51,50)+X.node(i)/50;
  require(z>1&&z<rat(26,25));
  for(int j=0;j<k;j++){
   B t=3*Y.node(j),w=freq(z,t,f.m)/2;
   require(w>0&&!has0(t)&&!has0(4*w+t));
   y[j]=scaledTrace(f,z,t);
  }
  BS v=Y.trans(y);
  for(int j=0;j<k;j++)p[j][i]=v[j];
 }
 B err=tol+charge; BS a(k);int N=768;
 for(int j=0;j<k;j++){
  BS v=X.trans(p[j]);a[j]=v[0];
  for(int i=1;i<n;i++)err=err+bound(v[i]);
 }
 err=upper(err+deriv(a)/N);require(arb_is_finite(err.x));
 B z=hull(1,rat(26,25)),cost;
 for(int j=0;j<N;j++){
  B t=hull(rat(6*j-3*N,N),rat(6*j+6-3*N,N));
  B x=rat(abs(6*j+3-3*N)-3,N),y=x+rat(6,N);
  B U=inflate(val(a,rat(2*j+1-N,N)),err);
  B w=freq(z,t,f.m)/2,X0=PI()*(4*w+t);
  B h=x>0?x/expm1(2*PI()*x):1/(2*PI());
  if(spin2==2){
   if(upper(X0)<0)continue;
   if(lower(X0)>0){
    B neg=large(0,-lower(U+exp(-8*PI()*w)+exp(-2*X0)));
    h=small(h,neg*(j<N/2?y/(-expm1(-2*PI()*y)):h)/(-expm1(-2*lower(X0))));
   }
  }else{
   B neg=large(0,j<N/2?upper(U):-lower(U));
   h=small(h,small(y/(1+exp(2*PI()*x)),neg*y/(1+exp(2*PI()*lower(t)))));
  }
  cost=cost+upper(h*mode.angular(upper(w)));
 }
 B fee=upper(cost*rat(6,N)*(1+sq(rat(26,25)))/(16*sq(PI())));
 require(arb_is_nonnegative(fee.x)&&charge<decimal("1e-5"));
 static mutex io;
 lock_guard<mutex> lk(io);
 cout<<"FIT "<<M<<" "<<n<<" "<<k<<" "<<upper(f.res).str(10)<<" "<<charge.str(10)<<" "<<err.str(10)<<" "<<fee.str(20)<<endl;
 return fee;
}
