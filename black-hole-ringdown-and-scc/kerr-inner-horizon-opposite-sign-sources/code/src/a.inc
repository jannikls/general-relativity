// Connection on x = it/w. Incoming v (conjugate of outgoing Y) at r+.
struct Ext {
 C L,a,b,c;
 Ext(const Kerr&k,int m,B w,B Q):
 L(0,2*k.d*w),a(6,-4*k.t*w),b(-2*w*(2*k.t*w-m*k.a),-6*k.d*w),c(6-Q,-10*k.t*w){}
 C amplitude(B T,int dep=88){
   B t=L.imag()*B(2)/5;
   // t(t-L) H'' + (2t^2+a t+b) H' + (10t+c) H = 0
   C h(1),j,U(1),V;
   B q=B(9)/10;
   int N=dep;
   for(;;N+=12){
     B n=N+1;
     if((1+bound(a)/n+bound(c)/sqr(n)+t*(2/n+10/sqr(n))/q)*t<q*L.imag())break;
     require(N<2000);
   }
   for(int n=1;n<=N;n++){
     C u=((c+(n-1)*(a+n-2))*h*t+(2*n+6)*sqr(t)*j)/(n*((n-1)*L-b));
     j=h;h=u;U=U+u;V=V+n*u;
   }
   auto tail=[&](B H,B step){
     U=inflate(U,9*H);V=inflate(V,9*(N+10)*H)/step;
   };
   tail(large(bound(h),q*bound(j)),t);
   while(t<T){
     B e=small(T-t,t*B(21)/100);
     C D=t*(t-L),D1=2*t-L,P=b+t*(a+2*t),P1=a+4*t,R=c+10*t;
     N=dep+int(t.guess()*2);
     for(;;N+=16){
       B n=N-1;
       if(e*(bound(D1)+bound(P)/n)+sqr(e)*(1+bound(P1)/n+bound(R)/sqr(n))/q+
         powi(e,3)*(2/n+10/sqr(n))/sqr(q)<q*floorMag(D))break;
       require(N<2000);
     }
     C f=U,g=V,M[2],J[2];
     for(int col=0;col<2;col++){
     C u,v(1-col),z(col);
     U=v+z;V=z;
     C aa=-e*P/D,ab=-e*D1/D,ba=-sqr(e)*R/D,bb=-sqr(e)*P1/D,bc=-sqr(e)/D,cc=-powi(e,3)/D;
     for(int n=0;n<N-1;n++){
       C next=((n+1)*(aa+n*ab)*z+(ba+n*bb+n*(n-1)*bc)*v+(2*n+8)*cc*u)/((n+1)*(n+2));
       u=v;v=z;z=next;
       U=U+z; V=V+(n+2)*z;
     }
     tail(large(bound(z),large(q*bound(v),sqr(q)*bound(u))),e);
     M[col]=U;J[col]=V;
     }
     U=M[0]*f+M[1]*g*e;V=J[0]*f+J[1]*g*e;
     t=t+e;
   }
   C F=powi(t,5)*U,Fp=powi(t,4)*(5*U+t*V);
   C A=a-10,B0=b+10*L,P=c-5*a+30,R=-5*b-30*L;
   B u=bound(L)/t;require(u<1);
   B alpha=lower(2-(bound(A+2*L)+bound(B0)/t)/(t*(1-u)));require(alpha>1);
   B beta=upper((bound(P)+bound(R)/t)/(1-u));
   B sup=(bound(F)+bound(Fp)/alpha)*exp(beta/(alpha*t));
   B tv=(bound(Fp)+sup*beta/t)/alpha;
   C z( B(1)/2 ),prev,Y(1),Z=z;
   int nmax=int(2*t.guess())-2;
   for(int n=1;n<=nmax;n++){
     C y=-(P*z+R*prev/t)/(n*t);
     C next=(y+((1-n-A)*z+((n-1)*L-B0)*prev/t)/t)/2;
     Y=Y+y;Z=Z+next;prev=z;z=next;
   }
   B err=sup*((bound(P*z+R*prev/t)/(nmax+1)+bound(R*z/t)/(nmax+2))/t)
    +tv*(bound((-nmax-A)*z+(nmax*L-B0)*prev/t)+bound(((nmax+1)*L-B0)*z/t))/t;
   return inflate(Y*F+Z*(1-L/t)*Fp,err);
 }
};
B poleval(const Eigen&g,int m){
 B p;
 for(int j=0;j<int(g.v.size());j++) p=p+((m>0&&j%2)?-1:1)*sqrt(B(2*j+5)/2)*g.v[j];
 return sqr(inflate(p,g.err));
}
B reduced(const Kerr&k,int m,B w,B Q){
 B d=k.d,D=4*sqr(d),H=2*k.r*w-m*k.a,K=2*k.t*w-m*k.a;
 Jet a=series(k,2,m,1,false,C(w),C(Q)),b=series(k,2,m,-1,false,C(w),C(Q));
 B F=star(2,m,k.a,d,w,Q);require(F>0);
 return norm(wedge(a.y,b.y))*sqr(D)*F/
   (2*k.r*(4*sqr(H)+D)*(4+sqr(H/d))*(powi(d,4)/4)*16*(D+sqr(K))*(D+4*sqr(K)));
}
