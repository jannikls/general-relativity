#include "direct.hpp"
#include "odd.hpp"
Result odd_direct(C w,C W,char same){
 Mode E{same,2,w+W/2},B{same,2,-w+W/2},P{'B',3,W};
 OddSource src{E,B,P};
 bool high=prec>256;
 int N=high?144:106,order=high?20:15,K=high?72:56;
 Gauss gl(order);
 C R0=long(ceil((high?38:30)/w.val())),R1=(high?40:32)/W;
 C x0=rat(1,2),start=2+x0;
 auto eh=E.horizon(N),bh=B.horizon(N),ph=P.horizon(N);
 Path pe(E,start,E.near(eh,x0),N),pb(B,start,B.near(bh,x0),N),pp(P,start,P.near(ph,x0),N);
 C inner,fast,slow,tail;
 auto density=[&](C r,Y z,Y o,Y p){return p.v*src(r,z,o)/lapse(r);};
 // The endpoint is integrable. x=(r-2)=t^6/2 damps the log phase.
 for(int k=0;k<4;k++)inner+=gl.integrate(rat(k,4),rat(k+1,4),[&](C t){
   C x=powC(t,6)*x0;
   return 6*x/t*density(2+x,E.near(eh,x),B.near(bh,x),P.near(ph,x));
 });
 auto advance=[&](C last,C stop,double om){
   double h=min((high?.24:.28)*(last.val()-2),3.7/om);
   return (stop.val()-last.val()<=h)?stop:last+realD(h);
 };
 for(C l=start;l.val()<R0.val();){
   C end=advance(l,R0,w.val());
   inner+=gl.integrate(l,end,[&](C r){return density(r,pe.eval(r),pb.eval(r),pp.eval(r));});
   pp.move(end);pe.move(end);pb.move(end);l=end;
 }
 Outer ez(E,K),ob(B,K),out(P,K);
 Scat e=ez.decompose(pe,R0),o=ob.decompose(pb,R0);
 // Factor the rapid phases before evaluating the two cross products.
 for(int s:{-1,1}){
   Path path=pp;C slope=s*I()/(2*w),amp=amplitude(e,s)*amplitude(o,-s);
   for(int k=0;k<(high?22:16);k++){
     C l=R0+slope*(4*k),h=l+4*slope;
     fast+=amp*gl.integrate(l,h,[&](C r){
       return expC(2*s*I()*w*star(r))*density(r,ez(s,r),ob(-s,r),path.eval(r));});
     path.move(h);
   }
 }
 auto common=[&](C r,Y p,int sp){
   C s0;
   for(int s:{-1,1})s0+=amplitude(e,s)*amplitude(o,s)*expC((s+sp)*I()*W*star(r))*density(r,ez(s,r),ob(s,r),p);
   return s0;
 };
 for(C l=R0;l.val()<R1.val();){
   C end=advance(l,R1,W.val());
   slow+=gl.integrate(l,end,[&](C r){return common(r,pp.eval(r),0);});
   pp.move(end);l=end;
 }
 Scat p=out.decompose(pp,R1);
 for(int s:{-1,1}){
   C amp=amplitude(e,s)*amplitude(o,s);
   tail+=amp*amplitude(p,-s)*gl.integrate(0,1,[&](C u){
     C r=R1/u;
     return density(r,ez(s,r),ob(s,r),out(-s,r))*r/u;
   });
   C slope=s*I()/(2*W);
   for(int k=0;k<(high?18:13);k++){
     C l=R1+slope*(5*k),h=l+5*slope;
     tail+=amp*amplitude(p,s)*gl.integrate(l,h,[&](C r){
       return expC(2*s*I()*W*star(r))*density(r,ez(s,r),ob(s,r),out(s,r));});
   }
 }
 C A=-1/(4*I()*W*p.in*e.in*o.in);
 return {A*(inner+fast+slow+tail),A*inner,A*fast,A*slow,A*tail};
}
