// Simultaneous prediction from a multiscale von Mises-Fisher point process.
R upper(int nt){
 R s("0.29"),h=92,c("2.5"),q=R(1)/12,r=s*(1-q),slack("1.00001");
 R record;
 // First 13 levels. Higher levels are retained for the analytic tail.
 for(int j=0;j<=12;j++){
   R cost=1+ln(slack*c/r)+r/(2*c)+lp(slack*pi()*h/(3*c))+R("1e-10");
   record=record+r*cost;
   c=c*4;h=h*256;r=r/12;
 }
 record=record+R("1e-10");
 show("record",record);
 check(R("2.23159482")<record&&record<R("2.23159483"),"record normalization");
 const int D=2048,lo=-32*D,hi=62*D;
 vector<R> sums(nt); vector<thread> pool;
 for(int t=0;t<nt;t++)pool.emplace_back([&,t]{
   R ratio=ex(R(1)/D),a=slack/92,b=slack/(pi()*pi()*s);
   int start=lo+(hi-lo)*t/nt,end=lo+(hi-lo)*(t+1)/nt;
   R u=ex(R(start)/D);
   for(int i=start;i<end;++i){
     R x=a*u*ratio,d,p=R(11)/12;
     for(int j=0;j<=12;j++){
       if(x<160)d=d+p*ex(0-x);
       x=x/256;p=p/12;
     }
     check(0<d,"multipliers");
     sums[t]=sums[t]+realG(b/(d*u*u))*u*(ratio-1);
     u=u*ratio;
   }
   flint_cleanup();
 });
 for(auto&t:pool)t.join();
 R middle;for(R a:sums)middle=middle+a;
 R small=70*ex(-32),big=R("1e-9"),low=R("1e-8");
 show("integral_majorant",middle+small+big);
 R U=record+middle+small+big+low;
 show("upper",U);
 return U;
}
