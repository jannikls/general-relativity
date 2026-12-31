// Joint bounds for the complex detuning and real-axis monodromy.
// Use the Pauli conventions in the radiation and mode chapters.
#include "grproof/arb_core.hpp"
#include <iostream>
using namespace grproof;
using C = Acb;
Arb sq(const Arb &x) { Arb z; arb_sqr(z.v,x.v,precision); return z; }
Arb R(int n,int d=100){return Arb(n)/d;}
Arb unit(int i,int N){return hull(R(i,N),R(i+1,N));}
void keep(Arb& m,const Arb& x,const char* why){
 if(!(x>0))throw std::runtime_error(std::string(why)+" "+x.str());
 arb_min(m.v,m.v,lower(x).v,precision);
}
struct Path{C t,dt,B,W0,rat1,rat2; Arb cot;bool loop;};
std::vector<Path> paths(){
 std::vector<Path> a;
 C beta(1,R(90));
 for(int j=0;j<=640;j++){
   C z;
   if(j==640){Arb b=hull(-R(1,400),R(1,400));z=C(b,b);}
   else{C arg=-beta*(6*unit(j,640));acb_exp(z.v,arg.v,precision);}
   C t=1/(1+z*z),p=z*t;
   for(auto u:{t,1-t})a.push_back({u,beta*p*p,beta,beta*p,0,0,0,false});
 }
 Arb ch,sh,b=R(235);
 arb_sinh_cosh(sh.v,ch.v,b.v,precision);
 require(ch<6,"ellipse domain");
 for(int j=0;j<512;j++){
   Arb u=pi()*unit(j,512),cs,sn;
   arb_sin_cos(sn.v,cs.v,u.v,precision);
   C t=(1-C(cs*ch,-sn*sh))/2,p=C(sn*ch,cs*sh)/2;
   a.push_back({t,p,0,1,C(sn,sh)/(ch+cs),C(-sn,sh)/(ch-cs),
                -sh*ch/(sq(sh)+sq(sn)),true});
 }
 return a;
}
struct Geometry{
 Arb x,y,c,d,a,H,h,q,Q,M,v,k,e,Xi,rm,O,PR,K1,Kc;
 Geometry(int i,int j,int l,int nx,int ny){
   x=(21+unit(i,nx))/100;y=3*unit(j,ny)/100;a=(20+unit(l,nx))/100;
   H=sq(a); c=1+y;d=1+x+c;h=1/(1+x+sq(x)+c*d+H);Xi=1+h*H;
   q=x*(1-h*(1+x+sq(x)+H))-H;Q=sqrt(q);
   M=(1+x)*(1-h*(1+sq(x)+H))/2;v=M/Q;
   Arb b=sq(M)-q*(1-h*H);
   k=sqrt(sq(b)+4*h*H*sq(q));e=2*q*H/(k+b);
   rm=1+y/2;O=a*Xi/(sq(rm)+H); PR=sq(rm)-e;
   K1=h*(1-x)*(1+d);Kc=h*(c-x)*(c+d);
   require(q>0&&b>0&&(k>0)&&(e>0)&&(10*e<1),"geometry");
   for(auto r:{Arb(1),c}){
     Arb A=sq(r)+H,K=h*(r-x)*(r+d),P=sq(r)-e;
     Arb U=(M*e-q*r)/(Q*P),T=3*v/2+3*U;
     Arb L=Q*(M*r-q)*(H+e)*y*K/(k*P*A);
     require(K>0&&K<A&&(O*(r+rm)/(2*A)<R(21)),"endpoints");
     require(T-U>0&&T-U<R(175)&&(abs(L)<R(1)),"seed");
   }
   if(j==0){
     Arb U=(M*e-q)/(Q*(1-e)),T=3*v/2+3*U;
     Arb g=-2*Q*(M-q)*O/k;
     require(U<0&&U>-R(30)&&(T>0)&&(T<R(145)),"limit constants");
     require(sq(R(173)-U)-sq(T)>R(245)*K1&&sq(R(227)+U)-sq(T)>R(245)*K1,"base H");
     require(sq(g)/K1+4*sq(O/K1)>R(45)&&abs(6*O+2*g*T)<R(12)*K1,"base m");
   }
 }
 void check(const Path& p,Arb *mg)const{
   C t=p.t,dt=p.dt,r=1+y*t,K=h*(r-x)*(r+d),P=r*r-e,W=p.W0/sqrt(K);
   C U=-Q/r+e*(M*r-q)/(Q*r*P),TW=(3*v/2+3*U)*W,UW=U*W;
   C C1=y*dt*(3*h*(2*r+d-x)/(4*K)-3*r/P);
   if(!p.loop){
     C C0=3*p.B*(1-2*t)/4+C1;
     C F=p.B*(r*r+H)/K+2*q*(H+e)*y*y*dt/(k*P);
     C G=2*Q*(M*r-q)*(H+e)*y*W/(k*P);
     C f=O*(p.B*(t-R(50))*(r+rm)/K-2*q*PR*y*dt/(k*P));
     C g=-2*Q*(M*r-q)*O*PR*W/(k*P);
     Arb X=F.im()-abs(G.im()), Y=F.re()-abs(G.re())-R(201,10000)*abs(W.re());
     keep(mg[0],Y-X,"spiral Y");
     keep(mg[0],R(45)*X-abs(W.im()),"spiral L");
     keep(mg[0],R(35)*X-abs(f.im())-abs(g.im()),"spiral m");
     keep(mg[0],R(125)*X-abs(C0.re())-abs(TW.re())-abs(UW.im()),"spiral constant");
     return;
   }
   Arb ci=3*p.cot/2+C1.im();
   // Initial angular frequency uses the same x,a. ANGULAR lower bound for nu.
   Arb z=H-R(4);
   Arb gain=sqrt(R(1807,1000)+18*z+130*sq(z)+2*(R(22)-x))-R(1344,1000);
   keep(mg[1],W.re()-abs(W.im()),"lambda slope");
   for(int end:{0,1}){
     Arb i=(end?c:Arb(1)),Oi=a*Xi/(sq(i)+H),Pi=sq(i)-e;
     Arb hm=Oi*(1+c)/(end?K1:Kc);
     C rat=(end?p.rat2:p.rat1);
     C f=Oi*(rat*(r+i)/K-2*q*Pi*y*dt/(k*P));
     C g=2*Q*(M*r-q)*Oi*Pi*W/(k*P); // A1=iTW-sm*g
     auto test=[&](int sign,int j,Arb L,Arb tilt,bool slope){
       for(int eps:{-1,1}){
       Arb rr=L*W.re()+tilt*j*g.re();
       if(!slope)rr=rr+sign*UW.re()+eps*tilt*TW.im();
       Arb s3=eps*j*f.re(),s12=eps*(tilt*(L*W.im()+(slope?Arb(0):sign*UW.im()))-j*g.im());
       if(!slope){s3=s3+ci;s12=s12+TW.re();}
       Arb det=sq(rr)-(1+sq(tilt))*(sq(s3)+sq(j*hm))-sq(s12);
       require(rr>0,"tilted trace");
       if(!(det>0))throw std::domain_error("ellipse "+std::to_string(sign)+" j "+std::to_string(j)+" L "+L.str()+" det "+det.str()+" rr="+rr.str()+" s3="+s3.str()+" s12="+s12.str()+" hm="+hm.str());
       keep(mg[slope?2:1],det,"tilted determinant");}
     };
     for(int s:{-1,1}){
       test(s,0,(s<0?R(183):R(263)),0,false);
       test(s,1,(s<0?R(174)+gain:R(245)),R(40),false);
       test(s,2,R(227)+R(90)*gain,R(70),false);
     }
     test(1,1,R(65),R(70),true);
   }
 }
};

struct Cover {
 Arb mg[3]={10,10,10};
 int leaves=0,mass=0;
 void visit(int i,int j,int k,int nx,int ny,const std::vector<Path>& ps,
            const std::vector<int>& pending){
    std::vector<int> reject;
    try{
       Geometry g(i,j,k,nx,ny);
       for(int id:pending){
          try{
              g.check(ps.at(id),mg);
              ++leaves;
              mass+=16/nx*(64/ny)*(16/nx);
          }catch(const std::runtime_error&){if(ny==64)throw; reject.push_back(id);}
           catch(const std::domain_error&){if(ny==64)throw; reject.push_back(id);}
       }
    }catch(const std::domain_error&){if(ny==64)throw; reject=pending;}
    if(reject.empty()) return;
    require(ny<64,"grid exhausted");
    const int split=nx<16 ? 2 : 1;
    for(int ii=0;ii<split;ii++) for(int jj=0;jj<2;jj++) for(int kk=0;kk<split;kk++)
        visit(split*i+ii,2*j+jj,split*k+kk,nx*split,ny*2,ps,reject);
 }
};
int main(int argc,char **argv){
 try{
   require(argc==2 && precision==256,"precision/argument");int id=std::stoi(argv[1]);
   require(id>=0&&id<16,"id");
   auto ps=paths(); Cover cert; std::vector<int> all;
   require(ps.size()==1794,"contour subintervals");
   for(int i=0;i<1794;i++)all.push_back(i);
   for(int l=0;l<2;l++)cert.visit(id%2,id/2,l,2,8,ps,all);
   require(cert.mass==1024*1794,"coverage");
   std::cout<<id<<" "<<cert.leaves<<" "<<cert.mass;
   for(auto& m:cert.mg)std::cout<<" "<<m.canonical(12);
   std::cout<<"\n";
 }catch(const std::exception&ex){std::cerr<<argv[1]<<" "<<ex.what()<<"\n";return 1;}
}
