#include "base.hpp"
#include <flint/arb_hypgeom.h>
// Wilson face and one, two or three attached five-face disks. All finite
// products are in the representation ring. Remainder bounded in sup norm.
R bessel(int n,R x){R y;arb_hypgeom_bessel_i(y.v,R(n).v,x.v,precision);return y;}
struct Face{
 int g,n; R b,c,t;V u;
 int d(int i)const{return g==2?i+1:lab[i].d;}
 Face(int g,int k):g(g),n(g==2?6:countR(5)),b(q(k,1000000)){
  if(g==2){c=2*bessel(1,b)/b;for(int i=0;i<=15;i++)u.push_back(bessel(i+1,b)/bessel(1,b));}
  else{u=raw(b,countR(15));c=u[0];for(int i=0;i<int(u.size());i++)u[i]=u[i]/(d(i)*c);}
  t=ex(b)/c-1;
 }
 V prod(const V &v,const V &w)const{
   V r(u.size());
   for(int i=0;i<int(v.size());i++)if(!arb_is_zero(v[i].v))
    for(int j=0;j<int(w.size());j++)if(!arb_is_zero(w[j].v)){
     R x=v[i]*w[j];
     if(g==2){for(int k=abs(i-j);k<=i+j;k+=2)inc(r.at(k),x);}
     else for(auto [k,m]:mul(i,j))inc(r.at(k),m*x);
    }
   return r;
 }
 void pages(){
   R tail=t,H;V p(n),v(1,R(1));
   for(int i=1;i<n;i++){
     p[i]=d(i)*power(u[i],5);
     inc(H,p[i]*d(i));tail=tail-d(i)*d(i)*u[i];
   }
   R other=tail,mx=0;
   for(int i=n;i<int(u.size());i++){inc(other,-d(i)*d(i)*u[i]);mx=peak(mx,u[i]);}
   R eps=pos(tail)*p4(peak(mx,pos(other)/289)),M[4];
   for(int k=1;k<=3;k++){
     v=prod(v,p);
     R m;
     for(int i=0;i<int(v.size());i++)inc(m,v[i]*u[i]*d(i));
     M[k]=inflate(m,hi(k*eps*power(H+eps,k-1)));
   }
   auto show=[](R a){cout<<" "<<-ceil12(-a)<<" "<<ceil12(a);};
   show(t);show(M[1]);show(M[2]);show(M[2]-sq(M[1]));
   show(M[3]-3*M[1]*M[2]+2*power(M[1],3));cout<<endl;
 }
};
int main(int argc,char **argv){
 Precision bits(stoi(argv[1]));init();cout<<"bits "<<precision<<endl;
 R opt=sqrt(R(421))-20,m=opt/21;
 R kp=m*ex(-opt)/power(1+m,20),fp=q(1,40)/power(q(41,40),41);
 cout<<"majorants "<<-ceil12(-kp)<<" "<<ceil12(kp)<<" "<<-ceil12(-fp)<<" "<<ceil12(fp)<<endl;
 for(int g:{2,3}){
  for(R cap:{kp,fp}){
   int l=1,r=20000;
   while(l+1<r){int k=(l+r)/2;if(Face(g,k).t<cap)l=k;else r=k;}
   require(Face(g,l).t<cap&&Face(g,r).t>cap,"grid");
   cout<<"polymer "<<g<<" "<<l<<" "<<r<<endl;
  }
  for(int b:g==2?vector<int>{1016000,1025049,1150000,1350000,2200000}:
        vector<int>{2385391,2400000,2430000,2600000,3000000,5500000,5700000}){
    cout<<"pages "<<g<<" "<<b;
    Face(g,b).pages();
  }
 }
}
