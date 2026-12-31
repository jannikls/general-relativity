// Fixed spin. u=1/w, e=E/w^2. The frame can absorb any upward energy shift.
struct Sc {
 B b0,b2,x,u;C b1,p,q;
 Sc(const Kerr&k,int m,B v,B E):u(v){
   B s=(2-m*k.a*u)/k.d;x=2*PI()*s;
   b0=7-E-sqr(u)/4;b2=sqr(k.d);b1=4*k.d*C(1,u);
   p=sqr(C(s+2,-2*u))+sqr(u)/4;
   q=sqr(C(s-2,2*u))+sqr(u)/4;
 }
 C eval(const Mesh::Node&t)const{return b0+b1*t.z+b2*t.z2-p*t.p-q*t.q;}
};
B rate(const Kerr&k,int m,B lo,B hi,B E,int h,int N=80){
 auto&g=grid(h,N);B H=g.H,dx=g.dx;
 Sc seed(k,m,(lo+hi)/2,E);
 BS A(N);for(int j=0;j<N;j++)A[j]=realball(sqrt(max(.20,bound(seed.eval(g.nodes[j])).guess())));
 B err=sqr(hi-lo)/4*(B(1)/4+(sqr(2*k.a/k.d)+B(17)/4)/(H-1));
 B best=-10000;
 for(B u:{lo,hi}){
   Sc s(k,m,u,E); B M=bound(s.b1)*H+s.b2*(4*sqr(H)-2),P=bound(s.p),Q=bound(s.q),sum;
   BS v(N);
   for(int i=0;i<N;i++)v[i]=norm(sqr(A[i])+s.eval(g.nodes[i]));
   for(int i=0;i<N;i++){
     int j=(i+1)%N;B amin=small(A[i],A[j]),df=bound(A[j]-A[i]),b=sqr(df/dx);
     B U=sqrt(upper(v[i]+b*sqr(u)))/(2*A[i]),V=sqrt(upper(v[j]+b*sqr(u)))/(2*A[j]);
     auto&z=g.nodes[i];
     B cur=M+P*z.Dp+Q*z.Dq+2*b;
     sum=sum+dx*((U+V)/2+(df*bound(U-V)/6+sqr(dx)*cur/24+err/2)/amin);
   }
   best=large(best,sum-s.x);
 }
 return upper(best);
}
int ht(const Kerr&k){return int(1000*log(B(27)/10/k.d).guess());}
// uniform on w>=W, all degrees >=l
B beyond(Kerr&k,int l,int m,B W,int n){
 B v=1/W,r=-10000;
 for(int i=0;i<n;i++){
   B a=v*i/n,b=v*(i+1)/n;
   B y=small(b,large(a,2*k.a/(l*(l+1))));
   B E=l*(l+1)*sqr(y)-4*k.a*y-sqr(k.a);
   r=large(r,rate(k,m,a,b,E,ht(k)));
 }
 return upper(r);
}
B vertlog(Kerr&k,int l,int m,B lo,B hi){
 B b2=sqr(B(l)+B(1)/2)-8-4*k.a*hi-(15+sqr(k.a))*sqr(hi)/2;
 if(!(b2>B(25)/4))return -1000;
 B b=sqrt(b2),s=2*PI()/k.d-k.d,w=large(lo,small(hi,2*b/s));
 if(!(4*b>k.d*hi))return -1000;
 return lower(log(sqrt(1-4/b2)*(2*b-3)*(2*b-1)/((2*b+3)*(2*b+1)))+
  s*w-PI()*m*k.a/k.d+2*b*(log(4*b/(w*k.d))-1));
}
B vertcharge(Kerr&k,int l,int m,B lo,B hi,B M){
 B p=bound(hull(lo,hi)-m*k.u);
 B z=large(0,lower(absolute(hull(lo,hi)-m*k.u)));
 B y=z>0?z/sinh(PI()*z/k.h):k.h/PI();
 return upper(k.f*ceilingG(l,m,k.a*hi)*(hi-lo)*16*((p+k.h/PI())*exp(-M)+y*exp(-M/2)));
}
Kerr spin(B a){return Kerr((1+sqrt(1-sqr(a)))/a);}
