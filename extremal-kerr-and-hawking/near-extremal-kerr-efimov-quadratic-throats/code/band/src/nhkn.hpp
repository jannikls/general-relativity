#pragma once
#include "angular.hpp"
// Synchronous square, m=2. Include the outward path in the diagonal of X^2.
int physical(R s,bool lower){
 const int L=27,m=2;
 R t=sq(s)/(1+sq(s)),b=2*sqrt((1-t)*(1-2*t)),w=2*m+m*m*sq(t);
 R shift=m*m*(5*sq(t)-6*t),g=sq(R(L)+rat(3,2))+shift-w;
 check(g.pos(),"physical tail");
 auto idx=[](int l,int j){return 2*(l-2)+j-1;};
 auto diag=[](int l,int j){return rat(-2*j,l*(l+1));};
 Band H(2*(L-1));
 for(int l=2;l<=L;l++){
  for(int j:{1,2}){
    int i=idx(l,j);
    R a=diag(l,j),x=X(l,j,m),v=m*(j==1?6*t-2:R(2)),c=-m*m*sq(t);
    H.add(i,i,sq(R(l)+rat(1,2))+shift+v*a+c*(sq(a)+sq(x)+sq(X(l-1,j,m)))
        -(lower&&l>=L-1?sq(w)/g:R(0)));
    if(l<L)H.add(i,i+2,x*(v+c*(a+diag(l+1,j))));
    if(l+1<L)H.add(i,i+4,c*x*X(l+1,j,m));
  }
  R F=sqrt(rat((l+1)*(l+1)-m*m,(2*l+1)*(2*l+3)))/(l+1);
  H.add(idx(l,1),idx(l,2),m*b*m*sqrt(R((l-1)*(l+2)))/(l*(l+1)));
  if(l<L){
   H.add(idx(l+1,1),idx(l,2),-m*b*F*sqrt(R((l-1)*l)));
   H.add(idx(l,1),idx(l+1,2),m*b*F*sqrt(R((l+2)*(l+3))));
  }
 }
 return H.inertia();
}
R area(R s){
 R z=sq(s),r=1+z,A=s.zero()?R(1):atan(s)/s;
 return rat(19,90)-rat(137,60)*r*sq(1-z)*((5+3*z)/(4*sq(r))+3*A/4);
}
void nhkn(){
 R root=bisect(0,1,160,[](R s){R c=area(s);return c.neg()?0:c.pos()?1:-1;});
 cout<<"AREA_ZERO "<<root.str(45)<<endl;
 auto eq=[](R x,R y){check(arb_contains_zero((x-y).v)&&ab(x-y)<pow2(-190),"endpoint");};
 eq(area(0)-1,rat(-241,45));eq(area(0),rat(-196,45));eq(area(1),rat(19,90));
 cout<<"AREA_ENDS -241/45 -196/45 19/90 jump +1"<<endl;
 R bf=bisect(R("0.36"),R("0.361"),98,[](R s){
   int a=physical(s,true);return a==physical(s,false)?a:-1;
 });
 cout<<"PHYSICAL_BF "<<bf.str(29)<<endl;
 // RN numerator of the general shift, through z^2. A=1-z/3+z^2/5+O(z^3)
 R a[3]={1,rat(-1,3),rat(1,5)},p[3]={-15,-30,-12},b[3]={15,25,37};
 for(int k=0;k<3;k++)for(int j=0;j<=k;j++)b[k]=b[k]+p[j]*a[k-j];
 eq(b[0],0);eq(b[1],0);eq(-b[2]/16,-2);
 eq(-sq(1-R(1))*(3*4*16*atan(R(1))+240)/32,0);
 // The symbolic rank proof covers all l,p. Exercise its boundary and large parameters.
 for(int l:{0,1,2,1000})for(R p:{R(0),pow2(-128),R(1),pow2(128)}){
   R D=R(l*(l+1))+sq(p)+rat(1,4);
   check(D.pos()&&arb_overlaps(D.v,(sq(l+rat(1,2))+sq(p)).v),"RN mass");
 }
 cout<<"RN_D positive boundary and stress checks"<<endl;
 cout<<"SHIFT RN -2 Kerr 0 R2 0"<<endl;
}
