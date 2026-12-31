#include "radial.hpp"
// Independent PV test, l=m=2. Interpolate J=|p|*(A+B)/2, with A,B
// the two probabilities, including the removable co-rotation point.
B intensity(Kerr& k,B w,B rad,bool box){
 auto eig=angular(2,2,2,k.a*w);
 B d=k.d,D=4*sqr(d),c=k.a*w;
 B dv=k.a*rad*(4+2*(c+k.a*rad));
 require(4*dv<eig.gap);
 C z=inflate(C(w),rad),Q=inflate(C(eig.E),dv)+sqr(k.a*z)-4*k.a*z;
 C h=2*k.r*z-2*k.a,t=2*k.t*z-2*k.a;
 Jet a=series(k,2,2,1,false,z,Q,box),b=series(k,2,2,-1,false,z,Q,box);
 C F=star(2,2,k.a,d,z,Q);
 require(t.real()>0);
 if(!box){
  B H=h.real(),K=t.real(),p=H/(2*k.r);
  B I=norm(wedge(a.y,b.y))*sqr(D)*F.real()/
    (2*k.r*(4*sqr(H)+D)*(4+sqr(H/d))*powi(d,4)/4*16*K*(D+sqr(K))*(D+4*sqr(K)));
  return I+p/2;
 }
 auto pm=[](C t,B x){return floorMag(t+C(0,x))*floorMag(t-C(0,x));};
 B den=2*k.r*4*pm(h,d)*pm(h,2*d)*sqr(d)/4*64*floorMag(t)*pm(t,2*d)*pm(t,d);
 require(den>0);
 return bound(sqr(a.val*b.der+a.der*b.val)*sqr(D)*bound(F)/den+bound(h)/(4*k.r));
}
void disk(Kerr&k){
 B d=k.d,u=2*k.u,r=B(1)/10000,w=u+r,c=w*k.a;
 auto eig=angular(2,2,2,u*k.a);
 B dv=k.a*r*(4+2*c);require(dv<eig.gap/4);
 C z=inflate(C(u),r),Q=inflate(C(eig.E),dv)+sqr(k.a*z)-4*k.a*z;
 require(bound(Q)<25&&u>1&&w<2);
 C t=2*k.t*z-2*k.a;
 C F=star(2,2,k.a,d,z,Q),H(4*sqr(d));
 C ratio=16*sqr(t)*(H+sqr(t))*sqr(H+4*sqr(t))/(sqr(H)*F);
 require(bound(ratio)<exp(B(30))&&floorMag(ratio)>exp(B(-20)));
 for(bool in:{true,false}){
  Jet jet=series(k,2,2,1,in,z,Q,true,true,true);
  require(jet.val+jet.der<exp(B(400)));
 }
 require(intensity(k,u,r,true)<exp(B(500)));
 B S;
 for(int i=0;i<6000;i++){
  B y=B(i)/100,v=1+2*d+y+B(1)/100;
  B D=sqrt((sqr(d)+sqr(y))*(9*sqr(d)+sqr(y)));
  B T=w+(2*w*v+2)/D;
  B P=sqr(T)+(25+3*sqr(d)/D+4*v*T+8*w*v)/D;
  S=S+large(1,P)/100;
 }
 B v=63,f=(2*w*v+2)/3600;
 B dev=f*(2*w+f)+(25+3*sqr(d)/3600+4*v*(w+f)+8*w*v)/3600;
 require(S<5000&&dev<sqr(u)-2*u*r-sqr(r));
 cout<<"GRONWALL "<<S.str(9)<<" DEV "<<dev.str(8)<<endl;
}
void solve(int spin,int panels,int n,B width){
 Kerr k(spin);disk(k);
 B w=2*k.u,h=width/(2*panels),pi=PI(),sum,loss;
 vector<B>x(n);vector<vector<B>> basis(n,vector<B>(n));
 for(int j=0;j<n;j++){
  B ang=pi*(2*j+1)/(2*n);
  for(int m=0;m<n;m++){B z=ang*m;arb_cos(basis[j][m].x,z.x,bits);}
  x[j]=basis[j][1];
 }
 for(int j=0;j<panels;j++){
  B ctr=(2*j+1)*h,lo=2*j*h,hi=lo+2*h;
  B maxJ,pv,err;
  for(int sign:{-1,1}){
   B M=intensity(k,w+sign*ctr,h*17/8,true);
   B rem=4*M/(powi(B(4),n)*(B(3)/4));
   vector<B> coef(n);
   for(int a=0;a<n;a++){
    B y=intensity(k,w+sign*(ctr+h*x[a]),0,false);
    for(int m=0;m<n;m++)coef[m]=coef[m]+basis[a][m]*y;
   }
   B s=rem;
   for(int m=0;m<n;m++){coef[m]=coef[m]*(m?2:1)/n;s=s+bound(coef[m]);}
   maxJ=maxJ+s;
   // Integrate (J(t)-J(0))/t on first panel by polynomial division.
   // Else Gauss-like integration of J(t)/t via recurrence for its moments.
   vector<B> moments(n);
   if(!j){
    moments[1]=2;
    for(int m=2;m<n;m++)
     moments[m]=(m%2?B(4)/(1-(m-1)*(m-1)):B(0))-2*moments[m-1]-moments[m-2];
   }else{
    // Solve the diagonally dominant moment recurrence by elimination.
    int K=n+120;vector<B> diag(K),rhs(K);
    diag[0]=1;rhs[0]=log(hi/lo);
    for(int m=1;m<K;m++){
     diag[m]=2*(2*j+1)-(m>1?1/diag[m-1]:B(0));
     rhs[m]=(m%2?B(0):B(4)/(1-m*m))-rhs[m-1]/diag[m-1];
    }
    B next=inflate(0,rhs[0]);
    for(int m=K-1;m>0;m--){
     next=(rhs[m]-next)/diag[m];
     if(m<n)moments[m]=next;
    }
    moments[0]=rhs[0];
   }
   for(int m=0;m<n;m++)pv=pv+sign*moments[m]*coef[m];
   // Chebyshev alias error for derivative on first panel via Markov.
   err=err+rem*(j?log(hi/lo):B(8*n*n));
  }
  B X=pi*(2*k.t*(w-hi)-2*k.a)/k.d;require(X>0);
  loss=loss+maxJ*2/expm1(X)*(j?log(hi/lo):log(hi)+14000);
  sum=sum+inflate(pv,err);
 }
 B result=2*sum/pi,debit=2*(loss+exp(B(-1000)))/pi;
 cout<<"PV "<<bits<<" "<<spin<<" width "<<width.str(5)<<" reference "<<result.str(13)<<" correction "<<debit.str(10)<<" bound "<<inflate(result,debit).str(10)<<endl;
 require(result+debit<0);
}
int main(int argc,char**argv){
 require(argc==2);bits=atoi(argv[1]);
 solve(900,12,56,B(6)/10);
 solve(990,7,56,B(15)/100);
}
