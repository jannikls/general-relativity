struct ApproxA{
 Cell& c; BS x,y;B error;
 ApproxA(Cell&c,Budget&b):c(c){
   B tol=decimal("1e-8");
   int n=max(12,1+int((log(8*c.AM/tol)/log(B(3))).guess()));
   require(n<500&&8*c.AM<tol*powi(B(3),n));
   b.an+=n;
   Grid g(n);x.resize(n);y.resize(n);
   for(int i=0;i<n;i++){
     B w=c.w+c.r*g.node(i),a=c.k.a*w;
     auto eig=angular(2,c.m,c.l,a,true);
     C A=Ext(c.k,c.m,w,eig.E+sqr(a)-2*c.m*a).amplitude(20,66);
     x[i]=A.real();y[i]=A.imag();
   }
   x=g.trans(x);y=g.trans(y);
   error=tol;
   for(BS* p:{&x,&y}){
    for(auto&v:*p){error=error+radius(v);v=center(v);}
    while(p->size()>2&&bound(p->back())<tol){error=error+bound(p->back());p->pop_back();}
   }
   error=upper(error);
 }
 C eval(B z){return C(val(x,z),val(y,z));}
 B derivbound(B u){
   B R=1+u+sqrt(sqr(u)+2*u),v;
   for(BS*p:{&x,&y}){
    B f;
    for(int i=int(p->size())-1;i>0;i--)f=f*R+i*i*bound((*p)[i]);
    v=v+f;
   }
   return upper(v);
 }
 B part(B mid,B r,int depth,Budget&b){
   B L=lower(mag(eval(mid))),u=r*5/3,loss=u*derivbound(u);
   require(L>4*error);
   if(!(2*loss<L)){
    require(depth<20);
    return part(mid-r/2,r/2,depth+1,b)+part(mid+r/2,r/2,depth+1,b);
   }
   Kerr k=c.k;int m=c.m,l=c.l;
   B D=4*sqr(k.d),W=c.w+c.rad,K0=2*k.t*W+2*k.a;
   B M=4*c.Jmax*(1+sqr(K0))*(D+4*sqr(K0))*(D+sqr(K0))*powi(W,5)/sqr(L-loss);
   B goal=decimal("1e-8");
   int n=max(6,1+int((log(8*M/goal)/log(B(9))).guess()));
   require(n<500&&8*M<goal*powi(B(9),n));
   auto& g=rule(n);B v,h;
   for(int i=0;i<n;i++){
     B z=mid+r*g.x[i],w=c.w+c.r*z,a=k.a*w,K=2*k.t*w-m*k.a;
     auto eig=angular(2,m,l,a,false,6);
     B Q=eig.E+sqr(a)-2*m*a,I=reduced(k,m,w,Q),T=thermal(w-m*k.u,k.h);
     B ratio=(D+4*sqr(K))*(D+sqr(K))*powi(w,5)/(4*norm(eval(z)));
     B f=ratio*g.y[i]*poleval(eig,m);
     v=v+f*(I-K*T);
     h=h+f*(I+(1+sqr(K))*T);
   }
   b.gn+=n;
   B re=sqr((L-loss)/(L-loss-error))-1;
   return k.f*c.r*r*inflate(v,goal+re*(bound(h)+goal));
 }
};
B bandintegral(Kerr k,int l,int m,B a,B b,bool ext,Budget&z){
 if(!(b>a))return 0;
 B mid=(a+b)/2,r=(b-a)/2;
 Cell c(k,l,m,mid,r);
 if(!c.ok(ext)){
   require(r>decimal("1e-8"));
   return bandintegral(k,l,m,a,mid,ext,z)+bandintegral(k,l,m,mid,b,ext,z);
 }
 if(!ext)return quad(c,decimal("1e-8"),z);
 c.bounds(true);
 ApproxA A(c,z);
 return A.part(0,1,0,z);
}
