#pragma once
#include "ball.hpp"
// Operands of A y''+B y'+C y=0. shift is 2 (ordinary), 1 (horizon), 1 (infinity).
struct Eq {
 Poly A,B,E;
 C coef(int k,int j)const{ // coefficient of r^k from term j
    return at(A,k+2-j)*(j*(j-1))+at(B,k+1-j)*j+at(E,k-j);
 }
 Poly solve(Poly y,int N,int shift)const{
   y.reserve(N+1);
   for(int m=int(y.size());m<=N;m++){
     int k=m-shift; C s;
     for(int j=max(0,k-6);j<m;j++){
       C c=coef(k,j);acb_addmul(s.z,c.z,y[j].z,prec);
     }
     y.push_back(-s/coef(k,m));
   }
   return y;
 }
};
struct Basis {Y minus,plus;};
struct Scat {C in,out; C R()const{return out/in;} C T()const{return 1/in;}};
Scat split(const Y& y,const Basis& q){
 auto &m=q.minus,&p=q.plus;C det=m.v*p.d-m.d*p.v;
 return {(y.v*p.d-y.d*p.v)/det,(m.v*y.d-m.d*y.v)/det};
}
struct Mode {
 char kind;int l;C w;
 int L()const{return l*(l+1);}
 int n()const{return (L()-2)/2;}
 // U = (V/f)*r^3*D and D = (nr+3)^2 for even, 1 otherwise
 pair<Poly,Poly> pot(Poly r)const{
  long h=n();
  if(kind!='Z')return {Poly{1},L()*r-Poly{kind=='B'?6:0}};
  Poly g=h*r+Poly{3};
  return {g*g,2*(h*h*(h+1)*r*r*r+3*h*h*r*r+9*h*r+Poly{9})};
 }
 Eq regular(C center)const{
   Poly r{center,1},x=r-Poly{2};auto [D,U]=pot(r);
   return {r*r*x*x*D,2*r*x*D,w*w*r*r*r*r*D-x*U};
 }
 Eq nearEq()const{
   Poly r{2,1};auto [D,U]=pot(r);
   return {Poly{0,1}*r*r*D,(2*r-2*I()*w*r*r*r)*D,(-C(1))*U};
 }
 Eq farEq(int s)const{
   long h=n();Poly D{1},U{L(),kind=='B'?-6:0};
   if(kind=='Z'){D={h*h,6*h,9};U={2*h*h*(h+1),6*h*h,18*h,18};}
   return {Poly{0,0,1,-2}*D,Poly{-2*s*I()*w,2,-6}*D,C(-1)*U};
 }
 Poly horizon(int N)const{return nearEq().solve({1},N,1);}
 Y near(const Poly& y,C x,bool rigorous=false)const{
   C r=2+x;Y g=horner(y,x);
   if(rigorous){
    int N=int(y.size())-1;auto e=nearEq(); C rho=rat(1,4),alpha,base;
    // At most six lagged terms. For m>N scale the recurrence by rho^m / m^2.
    for(int j=1;j<=6;j++){
      alpha+=powC(rho,j)*(magC(at(e.A,j+1))+magC(at(e.B,j))/N+magC(at(e.E,j-1))/(N*N));
      base+=magC(y[N-j+1])*powC(rho,N-j+1);
    }
    check(alpha<e.A[1] && x<rho,"Frobenius induction");
    C q=x/rho,b=up(base*powC(q,N+1)/(1-q));g.v.inflate(b);g.d.inflate(up(b*(N+1)/(x*(1-q))));
   }
   C ph=expC(-I()*w*star(r));return {ph*g.v,ph*(g.d-I()*w*g.v/lapse(r))};
 }
 Poly far(int s,int N)const{return farEq(s).solve({1},N,1);}
 Y exterior(const Poly& y,int s,C r,bool rigorous=false,bool phased=true)const{
   C u=1/r;Y g=horner(y,u);g.d=-g.d*u*u;
   if(rigorous){
     int N=int(y.size())-1;auto eq=farEq(s);C integral;
     for(int k=N;k<=N+4;k++){
       C c;for(int j=N-5;j<=N;j++)c+=y[j]*eq.coef(k,j);
       integral+=magC(c)*powC(u,k+1)/(k+1);
     }
     C D=eq.A[2],Vsum=u*sumabs(eq.E,u)/D,Fsum=integral/D;
     C error=up(Fsum*expC(Vsum/magC(w))/magC(w));
     // Volterra equation on real r for physical Jost wave and its tortoise derivative
     g.v.inflate(error);
     g.d.inflate(up((Fsum+Vsum*error+magC(w)*error)/lapse(r)));
   }
   C ph=phased?expC(s*I()*w*star(r)):C(1);
   return {ph*g.v,ph*(g.d+s*I()*w*g.v/lapse(r))};
 }
 Y step(C r,C h,Y y,int N)const{
   // Real-axis transfer. Cauchy on (psi,psi_r/scale) controls both remainders.
   C rho=h*5/2,lo=r-rho,hi=r+rho;
   check(C(2)<lo,"Cauchy disk");
   auto [D,U]=pot({lo});auto [Dhi,Uhi]=pot({hi});(void)Dhi;(void)U;
   C um=Uhi[0]+(kind=='B'?12:0);
   C B=2/(lo*(lo-2)),E=w*w*hi*hi/((lo-2)*(lo-2))+um/(lo*lo*(lo-2)*D[0]);
   C scale=magC(w)+1/(r-2);
   C tail=up(expC(rho*(scale+B+E/scale))*powC(h/rho,N)/(1-h/rho));
   Eq eq=regular(r);
   auto column=[&](C first,C second){
     auto p=eq.solve({first,second},N,2);Y a=horner(p,h);
     C t=up(tail*(first+second/scale));
     a.v.inflate(t);a.d.inflate(up(scale*t));return a;
   };
   Y a=column(1,0),b=column(0,1);
   return {a.v*y.v+b.v*y.d,a.d*y.v+b.d*y.d};
 }
 Scat certify()const{
   const int N=prec==256?176:304; C x=rat(1,8),r=x+2;Y y=near(horizon(N+32),x,true);
   double om=abs(w.val()); int R=int(ceil((prec==256?48:86)/om));
   while(r.val()<R){
     C h=realD(floor(min(.202*(r.val()-2),2.6/om)*65536)/65536);
     if((r+h).val()>=R)h=R-r;
     y=step(r,h,y,N); r+=h;
   }
   check((r-R).zero(),"endpoint");
   int K=prec==256?90:164;
   auto f=[&](int s){return exterior(far(s,K),s,r,true);};
   auto a=split(y,{f(-1),f(1)});
   C defect=norm2(a.T())+norm2(a.R())-1;
   check(defect.includes0() && defect.rad()<1e-22,"unitarity width "+defect.ball(7));
   return a;
 }
};
