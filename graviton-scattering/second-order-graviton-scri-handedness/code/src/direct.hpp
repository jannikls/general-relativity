#pragma once
#include "radial.hpp"
#include "angular.hpp"
// The Killing twist equation expanded to mixed order. All derivatives here are tortoise.
struct Source {
 Mode E,B,P;
 Weights g;
 C a,b,t,A1,A2;
 Source(Mode e,Mode o,Mode p):E(e),B(o),P(p),g{},a(-I()*E.w),b(-I()*B.w),t(-I()*P.w),
 A1(rat(E.L()*(B.L()+P.L()-E.L()),2)),A2(rat(B.L()*(E.L()+P.L()-B.L()),2)){
   if(E.kind=='Z')g=angular(E.l,B.l,P.l);
 }
 C K(C w)const{return I()*w*(E.kind=='Z'?g.K:-4*(A1+A2)/(P.L()*(P.L()-2)));}
 C operator()(C r,Y e,Y o)const{
   C u=1/r,u2=u*u,f=1-2*u,df=2*f*u2;
   C z=e.v,y=f*e.d,dv=f*o.d,v=o.v;
   if(E.kind=='P'){
     C F=A1*z*dv-A2*v*y;
     C dF=(A1-A2)*y*dv+(A1*(b*b+f*u2*B.L())-A2*(a*a+f*u2*E.L()))*z*v;
     return 4*u*(dF-2*f*u*F-t*(A1*b-A2*a)*z*v)/(P.L()-2);
   }
   long n=E.n();
   C h=n+3*u,d=3*u/h,dd=-n*d*d*f/3;
   C poly=n*n*(n+1)+3*n*n*u+9*n*u2+9*u*u2;
   C V=2*f*u2*poly/(h*h),dV=V*(2*u2-2*f*u-(3*n*n+18*n*u+27*u2)*f*u2/poly+6*f*u2/h);
   C dy=(a*a+V)*z;
   C q=r*v,dq=f*v+r*dv,ddq=df*v+2*f*dv+r*(b*b+f*u2*(B.L()-6*u))*v;
   C k=-d*f*u*z,dk=-(dd*f+d*df-d*f*f*u)*u*z-d*f*u*y;
   C J=-(a*d+V/(2*a))*z,dJ=-(a*dd+dV/(2*a))*z-(a*d+V/(2*a))*y;
   C L=g.A*(-k+d*y)+g.G*z*u,dL=g.A*(-dk+dd*y+d*dy)+g.G*(y-f*u*z)*u;
   C tx=-f*y/(2*a),rx=f*z/2,drx=(df*z+f*y)/2;
   C jt=(g.A*(k+d*y)-g.G*z*u)*b*q+g.A*J*dq+g.D*tx*u2*q;
   C jd=g.A*J*b*q+L*dq+g.D*rx*u2*q;
   C djd=g.A*b*(dJ*q+J*dq)+dL*dq+L*ddq+g.D*u2*(drx*q+rx*(dq-2*f*u*q));
   C ang=g.J*u2*(tx*b*q+rx*dq)+f*u2*((-r*V*z/(2*f)-2*k)*(g.D-(B.L()-2)*g.A)+z*u*g.Q/2)*q;
   return -(t*jt+djd-2*f*u*jd+ang)*u;
 }
};
// Gauss panels, with physical coordinate r and ordinary radial derivative.
struct Gauss {
 vector<pair<C,C>> nodes;
 explicit Gauss(int n){for(int k=0;k<n;k++){
   C x,w;arb_hypgeom_legendre_p_ui_root(acb_realref(x.z),acb_realref(w.z),n,k,prec);
   nodes.push_back({(1+x)/2,w/2});
 }}
 template<class F>C integrate(C left,C right,F f)const{
   C h=right-left,s;
   for(auto &[x,w]:nodes)s+=w*f(left+h*x);
   return h*s;
 }
};
struct Path {
 Mode m; C center; Poly a,b; Y seed; int N;
 Path(Mode M,C r,Y y,int n):m(M),N(n){reset(r,y);}
 void reset(C r,Y y){
   center=r;seed=y;auto eq=m.regular(r);
   a=eq.solve({1,0},N,2);b=eq.solve({0,1},N,2);
 }
 Y eval(C r)const{
   auto u=horner(a,r-center),v=horner(b,r-center);
   return {u.v*seed.v+v.v*seed.d,u.d*seed.v+v.d*seed.d};
 }
 void move(C r){reset(r,eval(r));}
};
struct Outer {
 Mode m; Poly down,upward;
 Outer(Mode M,int n):m(M),down(m.far(-1,n)),upward(m.far(1,n)){}
 Y operator()(int s,C r,bool phase=false)const{return m.exterior(s<0?down:upward,s,r,false,phase);}
 Scat decompose(const Path& p,C r)const{return split(p.eval(r),{(*this)(-1,r,true),(*this)(1,r,true)});}
};
C amplitude(Scat s,int direction){return direction<0?s.in:s.out;}
struct Result{C S,inner,fast,slow,tail;};
Result direct(C w,C W,int i,int j,int c,bool photons=false){
 Mode E{photons?'P':'Z',i,w+W/2},B{photons?'P':'B',j,-w+W/2},P{'B',c,W};
 Source src(E,B,P);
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
