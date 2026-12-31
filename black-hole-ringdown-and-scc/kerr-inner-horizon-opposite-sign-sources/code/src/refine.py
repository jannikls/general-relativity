"""Generate the higher-accuracy endpoint evaluator using the same kernels."""
from pathlib import Path
src=lambda name:Path('src/'+name).read_text()
a=src('c.inc').replace('B tiny(Kerr& k,B W,int m)','B tiny(Kerr& k,B W,int m,int l)').replace('B e=B(25)/4','B e=sqr(B(l)+B(1)/2)')
a=a.replace('B quad(Cell&c,B goal,Budget&b){','''B quad(Cell&c,B goal,Budget&b){
 if(c.m<0){
   c.bounds(false);
   B g=decimal("1e-30");
   int n=max(6,1+int((log(8*sqr(c.Jmax)/g)/log(B(9))).guess()));
   require(n<500&&8*sqr(c.Jmax)<g*powi(B(9),n));
   auto&rule0=rule(n);Kerr k=c.k;int m=c.m,l=c.l;
   B total;
   for(int i=0;i<n;i++){
     B w=c.w+c.r*rule0.x[i],p=w-m*k.u,K=2*k.t*w-m*k.a,a=k.a*w;
     auto eig=angular(2,m,l,a,true);
     B Q=eig.E+sqr(a)-2*m*a,I=reduced(k,m,w,Q)/K;
     total=total+rule0.y[i]*sqr(poleval(eig,m)*(I-thermal(p,k.h)));
   }
   b.gn+=n;
   return inflate(B(),k.f*c.r*sqrt(2*(bound(total)+g)));
 }''')
d=src('d.inc').replace('1e-8','1e-14').replace('amplitude(20,66)','amplitude(26,79)')
d=d.replace('BS x,y;B error;', 'BS x,y,N;B error,delta;')
d=d.replace('Grid g(n);x.resize(n);y.resize(n);','''B et=decimal("1e-16");
   n=max(n,1+int((log(8*c.Jmax/et)/log(B(3))).guess()));
   require(n<500&&8*c.Jmax<et*powi(B(3),n));
   Grid g(n);x.resize(n);y.resize(n);N.resize(n);''')
d=d.replace('x[i]=A.real();y[i]=A.imag();','''x[i]=A.real();y[i]=A.imag();
     B I=reduced(c.k,c.m,w,eig.E+sqr(a)-2*c.m*a),K=2*c.k.t*w-c.m*c.k.a;
     N[i]=poleval(eig,c.m)*(I-K*thermal(w-c.m*c.k.u,c.k.h));''')
d=d.replace('error=upper(error);','''error=upper(error);
   delta=et;N=g.trans(N);
   for(auto&v:N){delta=delta+radius(v);v=center(v);}
   while(N.size()>2&&bound(N.back())<et){delta=delta+bound(N.back());N.pop_back();}
   delta=upper(delta);''')
i=d.index('   B M=4*c.Jmax')
j=d.index('   b.gn+=n;',i)
d=d[:i]+'''   B R=1+u+sqrt(sqr(u)+2*u),ma;
   for(int i=int(N.size())-1;i>=0;i--)ma=ma*R+bound(N[i]);
   B factor=(D+4*sqr(K0))*(D+sqr(K0))*powi(W,5)/(4*sqr(L-loss));
   B M=upper(factor*(ma+1));
   B goal=decimal("1e-14");
   int n=max(6,1+int((log(8*M/goal)/log(B(9))).guess()));
   require(n<500&&8*M<goal*powi(B(9),n));
   auto& g=rule(n);B v,h;
   for(int i=0;i<n;i++){
     B z=mid+r*g.x[i],w=c.w+c.r*z,K=2*k.t*w-m*k.a;
     B ratio=(D+4*sqr(K))*(D+sqr(K))*powi(w,5)/(4*norm(eval(z)));
     v=v+ratio*g.y[i]*val(N,z);
     h=h+ratio*g.y[i];
   }
''' +d[j:]
d=d.replace('goal+re*(bound(h)+goal)','goal+(delta*(1+re)+re*l1(N))*(bound(h)+goal)')
main=src('spins.cpp').split('B mode(')[0]
soft=src('soft.cpp').split('int main')[0]
print(a,d,main,soft,src('fine.cpp'),sep='\n')
