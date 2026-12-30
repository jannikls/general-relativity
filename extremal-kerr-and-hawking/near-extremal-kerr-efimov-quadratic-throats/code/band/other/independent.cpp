// No primary solver includes, coefficient tables or numerical starting values.
#include <flint/arb.h>
#include <flint/flint.h>
#include <flint/fmpz_mat.h>
#include <iomanip>
#include <iostream>
#include <array>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <map>
#include <tuple>
using namespace std;
int bits;
void insist(bool ok,string s){if(!ok)throw runtime_error(s);}
struct B{
 arb_t a;
 B(long x=0){arb_init(a);arb_set_si(a,x);}
 B(const B&x){arb_init(a);arb_set(a,x.a);}
 B&operator=(const B&x){arb_set(a,x.a);return *this;}
 ~B(){arb_clear(a);}
 int sign()const{return arb_is_positive(a)?1:arb_is_negative(a)?-1:0;}
 bool zero()const{return arb_is_zero(a);}
 string show(int d=52)const{char*c=arb_get_str(a,d,0);string s(c);flint_free(c);return s;}
};
B decimal(string s){B b;insist(!arb_set_str(b.a,s.c_str(),bits),"input");return b;}
#define BI(op,fn) B operator op(const B&x,const B&y){B z; fn(z.a,x.a,y.a,bits);return z;}
BI(+,arb_add) BI(-,arb_sub) BI(*,arb_mul) BI(/,arb_div)
#define UNARY(op,fn) B op(const B&x){B z;fn(z.a,x.a,bits);return z;}
UNARY(sq,arb_sqr) UNARY(root,arb_sqrt) UNARY(ex,arb_exp) UNARY(ang,arb_atan) UNARY(ln,arb_log)
B operator-(B x){arb_neg(x.a,x.a);return x;}
B absb(B x){arb_abs(x.a,x.a);return x;}
B point(B x){arb_get_mid_arb(x.a,x.a);return x;}
B span(B x,B y){B z;arb_union(z.a,x.a,y.a,bits);return z;}
B widen(B x,B err){arb_add_error(x.a,err.a);return x;}
B two(int n){B z=1;arb_mul_2exp_si(z.a,z.a,n);return z;}
B ipow(B x,int n){B z;arb_pow_ui(z.a,x.a,n,bits);return z;}
B pi(){B z;arb_const_pi(z.a,bits);return z;}
bool operator<(const B&x,const B&y){return arb_lt(x.a,y.a);}
template<class Fn>B isolate(B lo,B hi,Fn test,int depth){
 int left=test(lo);insist(left && test(hi)==-left,"seed "+lo.show()+" "+hi.show());
 for(int k=0;k<depth;k++){
   B x=point((lo+hi)/2);int r=test(x);
   insist(r!=0,"unresolved at "+x.show());
   (r==left?lo:hi)=x;
 }
 insist(test(hi)==-left&&test(lo)==left,"bracket");
 return span(lo,hi);
}
// Monic Jacobi basis. Use exact integral norms and leading two powers to
// construct all links, no table of spin-raising matrix elements.
struct Mode{int l,j,n; B norm,sub,diag,up;};
B fact(int n){B z;arb_fac_ui(z.a,n,bits);return z;}
B norm2(int n,int a,int b){
 B lead=fact(2*n+a+b)/(two(n)*fact(n)*fact(n+a+b));
 return two(a+b+1)*fact(n+a)*fact(n+b)/((2*n+a+b+1)*fact(n)*fact(n+a+b)*sq(lead));
}
struct Basis{
 bool phys;int L;
 vector<Mode> q;
 vector<array<B,7>> xx,x,link;
 Basis(bool ph,int top):phys(ph),L(top){
   for(int l=ph?2:0;l<=L+2;l++)for(int j=ph?1:0;j<=min(l,2);j++){
     int a=ph?2+j:j,b=ph?2-j:j,n=l-(ph?2:j);
     B h=norm2(n,a,b),sub=l?B(n*(a-b))/(2*l):0;
     B diag=sub-B((n+1)*(a-b))/(2*l+2);
     B up=root(norm2(n+1,a,b)/h);
     q.push_back({l,j,n,h,sub,diag,up});
   }
   int count=int(q.size())-(ph?4:6);
   x.resize(count);xx.resize(count);link.resize(count);
   for(int i=0;i<count;i++){
     auto &r=q[i];x[i][0]=r.diag;
     xx[i][0]=sq(r.diag)+sq(r.up)+(r.n?sq(q[i-(ph?2:r.l==2?2:r.l==1?1:3)].up):B(0));
     for(int k=i+1;k<min(i+7,count);k++){
       auto &v=q[k];int dl=v.l-r.l,dj=v.j-r.j;
       if(!dj&&dl==1){x[i][k-i]=r.up;xx[i][k-i]=r.up*(v.diag+r.diag);}
       if(!dj&&dl==2)xx[i][k-i]=r.up*q[k-(ph?2:r.l==0?2:3)].up;
       if(abs(dj)==1&&dl==1)link[i][k-i]=dj*root(v.norm/r.norm);
       if(ph&&dj==1&&!dl)link[i][k-i]=(1+r.sub-q[k+2].sub)*root(v.norm/r.norm);
     }
   }
 }
 // Return the sign of the last pivot only after certifying all others.
 int pivot(B s,B E,bool penalty,bool complement=false)const{
   B z=sq(s),t=z/(1+z),shift=phys?4*(5*sq(t)-6*t):z;
   B cross=phys?4+4*sq(t):z+4*s;
   B gap=sq(B(L)+B(3)/2)+shift-E-(phys?cross:4*s);
   if(!(0<gap))return 0;
   B loss=penalty?sq(cross)/gap:B(0);
   int n=int(x.size());
   vector<array<B,7>> mat(n);
   B quad=phys?-4*sq(t):z;
   B low=phys?4*root((1-t)*(1-2*t)):s*root(12),high=phys?low:2*s;
   for(int i=0;i<n;i++){
     auto &r=q[i];B linear=phys?(r.j==1?12*t-4:B(4)):B(0);
     for(int k=0;k<min(7,n-i);k++)
       mat[i][k]=quad*xx[i][k]+linear*x[i][k]+(min(r.j,q[i+k].j)==0?low:high)*link[i][k];
     mat[i][0]=mat[i][0]+sq(B(r.l)+B(1)/2)+shift-E-(r.l>=L-1?loss:B(0));
   }
   if(phys){ // physical pivot can be the second component at degree two
     swap(mat[0][0],mat[1][0]);
     for(int k=2;k<7;k++)swap(mat[0][k],mat[1][k-1]);
   }
   for(int k=n-1;k>=1;k--){
     if(mat[k][0].sign()!=1)return 0;
     for(int i=max(0,k-6);i<k;i++)if(!mat[i][k-i].zero()){
       B u=mat[i][k-i]/mat[k][0];
       for(int j=i;j<k;j++)mat[i][j-i]=mat[i][j-i]-u*mat[j][k-j];
     }
   }
   return complement?1:mat[0][0].sign();
 }
 int sign(B s,B E=0)const{
    int a=pivot(s,E,true);return a==1?1:a==-1&&pivot(s,E,false)==-1?-1:0;
 }
 B eigen(B s,B right,int n)const{return isolate(-5,right,[&](B y){return sign(s,y);},n);}
 int cover(B l,B r,int want,int level=0)const{
    B w=span(l,r);
    if(want?sign(w)==want:pivot(w,0,true,true)==1)return 1;
    insist(level<20,"cover "+w.show());
    B m=point((l+r)/2);return cover(l,m,want,level+1)+cover(m,r,want,level+1);
 }
};
B kerr(const Basis& K){
 Basis c(false,13);
 B a=B(33)/100,b=B(35)/100,h=B(241)/100,j=B(242)/100;
 int n=c.cover(0,a,1)+c.cover(a,b,0)+c.cover(b,h,-1)+c.cover(h,j,0)+c.cover(j,4,1);
 insist(c.sign(a,B(1)/1000)==1&&c.sign(j,B(1)/1000)==1,"walls");
 cout<<"COVER "<<n<<endl;
 auto f=[&](B s){return K.sign(s);};
 cout<<"LOW "<<isolate(a,b,f,181).show()<<"\nHIGH "<<isolate(h,j,f,181).show()<<endl;
 for(int k:{30,250,230}){
   B e=K.eigen(B(k)/100,B(1)/4,189);
   insist(e.sign()==(k==230?-1:1),"D");
   cout<<"D"<<k<<" "<<e.show()<<endl;
   if(k==230)return e;
 }
 throw runtime_error("mass");
}
B physical(){
 Basis P(true,31);
 B x=isolate(B(35)/100,B(365)/1000,[&](B s){return P.sign(s);},140);
 cout<<"PHYSICAL "<<x.show(40)<<endl;return x;
}
void area(){
 // BPS (3.17) in the original b variable, including the radical.
 auto f=[](B s){
   B b=s/root(1-sq(s)),w=sq(b),r=root(1+w);
   B num=1233*sq(2*w+1)*ang(b/r)-b*r*((3184*w+7960)*w*w+3080*w-463);
   return (-2-num/(720*b*ipow(r,5)*(2*w+1))).sign();
 };
 cout<<"AREA "<<isolate(B(1)/2,B(95)/100,f,200).show(56)<<endl;
}
#include "rn.hpp"
#include "gauge.hpp"
#include "radial.hpp"
int main(int argc,char**argv){
 try{
   insist(argc==2,"bits");bits=stoi(argv[1]);flint_set_num_threads(1);
   cout<<"BITS "<<bits<<" FLINT "<<flint_version<<" THREADS "<<flint_get_num_threads()<<endl;
   Basis K(false,42);B d=kerr(K);area();B phys=physical();
   rn();gauge(phys);radial(K,d);
   cout<<"COMPLETE"<<endl;
 }catch(const exception&e){cerr<<"ERROR "<<e.what()<<endl;return 1;}
}
