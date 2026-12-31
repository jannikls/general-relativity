// Coupled cell-count entropy and prediction loss. Values in nats per N.
// Every candidate lower plane for K is an integral over a subset of bins.
const int P=25;
struct Sum5 {
 R base,price;
 R A[P],B[P];
};
struct Branch{
 R beta=R(".204"),goal=R("3.068");
 const Sum5& s;
 long boxes=0,depth=0;
 Branch(const Sum5& tot):s(tot){}
 R K(R t){
   R a;
   for(int i=0;i<P;++i){
     R v=s.A[i]-t*s.B[i];
     if(a<v)a=v;
   }
   return a;
 }
 // mode 0 checks the full x in (0,1) strip. The other modes
 // check both ends of the affine relaxation of x >= 1.
 void visit(R x,R y,R t,R u,int mode,int lev=0){
   check(++boxes<2000000 && lev<60,"dual subdivision");
   depth=max<long>(depth,lev);
   R k=K(u),h;
   if(!mode){
     if(y<1)h=0-ln(y)-(1/y-1)*lp(0-y);
     else check(arb_equal_si(y.x,1),"endpoint");
   }else h=R("2.77")*(1-x);
   if(goal<h+x*k+beta*(t-1))return;
   if(!mode && (u-t)<10*(y-x)){
     visit(x,(x+y)/2,t,u,mode,lev+1);visit((x+y)/2,y,t,u,mode,lev+1);
   }else{
     visit(x,y,t,(t+u)/2,mode,lev+1);visit(x,y,(t+u)/2,u,mode,lev+1);
   }
 }
 void solve(){
    visit(0,1,0,3,0);visit(R(".82"),R(".82"),0,3,1);visit(1,1,0,3,2);
    cout<<"dual_boxes "<<boxes<<" depth "<<depth<<endl;
 }
};
R upper(int nt){
 R r(".342"),h("113.5"),c("16.25"),p(".354"),eta("1.00001");
 R y(".01545"),a(72000),b(17);
 R record=eta*c*lp(r/(eta*c))+r*(lp(eta*c/r)+lp(eta*pi()*h/(3*c))+R("1e-10"));
 for(int j=0;j<=12;j++){
    record=record+y*(1+ln(eta*b/y)+y/(2*b)+lp(eta*pi()*a/(3*b))+R("1e-10"));
    y=y/14;a=a*256;b=b*4;
 }
 record=record+R("1e-10");show("record",record);
 check(R("2.67376994")<record&&record<R("2.67376995"),"record normalization");
 const int D=2048,lo=-32*D,hi=62*D;
 vector<Sum5> sums(nt);vector<thread> pool;
 for(int k=0;k<nt;k++)pool.emplace_back([&,k]{
   int begin=lo+(hi-lo)*k/nt,end=lo+(hi-lo)*(k+1)/nt;
   R rat=ex(R(1)/D),u=ex(R(begin)/D),g=eta*pi()/(6*c);
   auto& part=sums[k];
   R m0,m1,m2;int m=P-1;
   auto save=[&]{
      R t=R(m+1)/8;
      part.A[m]=m0-m2*t*t;part.B[m]=2*(m1-t*m2);
      m--;
   };
   for(int i=begin;i<end;i++){
      R top=u*rat,x=eta*top/72000,z=g*top;
      while(m>=0 && !(z*(m+1)<8))save();
      R q(".01545"),d;
      for(int j=0;j<=12;j++){
        if(x<160)d=d+q*ex(0-x);
        x=x/256;q=q/14;
      }
      R e,L;
      if(eta*top/h<160)e=ex(0-eta*top/h);
      if(z<1)L=pw(1-z,2);
      R Z=1-p*e*L;
      d=d+r*e/Z;
      check(0<d&&0<Z,"precision");
      R v=eta/(pw(pi()*u,2)*d),width=top-u;
      part.base=part.base+width*realG(v);
      if(m>=0 || z<1){
        R root=sq(1+4*v),slope=lp((root+1)/(2*v))/root;
        R w=width*v*slope*e*e/(Z*Z*d);
        part.price=part.price+w*L;
        m0=m0+w;m1=m1+w*z;m2=m2+w*z*z;
      }
      u=top;
   }
   while(m>=0)save();
   flint_cleanup();
 });
 for(auto &t:pool)t.join();
 Sum5 tot;
 for(auto& q:sums){
   tot.base=tot.base+q.base;tot.price=tot.price+q.price;
   for(int j=0;j<P;j++){tot.A[j]=tot.A[j]+q.A[j];tot.B[j]=tot.B[j]+q.B[j];}
 }
 for(int j=0;j<P;j++){
    check(0<tot.B[j],"plane monotonicity");
    show("intercept_"+to_string(j),tot.A[j]);show("slope_"+to_string(j),tot.B[j]);
 }
 show("base",tot.base);show("price",tot.price);
 Branch bb(tot);bb.solve();
 R net=r*(bb.goal-p*tot.price);
 show("net",net);
 R U=record+tot.base-net+R("2e-8");
 show("upper",U);
 check(ex(62)*eta<72000*pw(256,12),"tail transition");
 check(2*20*ex(-31)*99<R("1e-9"),"upper tail");
 check((R(13)*50+30)/pw(14,13)<R("1e-10"),"record tail");
 return U;
}
