#pragma once
#include "balls.hpp"
// Symmetric upper band. Reverse elimination leaves the monopole for last.
struct Band {
 vector<array<R,8>> a;
 explicit Band(int n):a(n){}
 R& at(int i,int j){if(j<i)swap(i,j);return a.at(i).at(j-i);}
 void add(int i,int j,R x){R &r=at(i,j);r=r+x;}
 int inertia(bool firstOnly=false) {
  int count=0;
  for(int k=int(a.size())-1;k>=0;k--){
   R d=at(k,k);
   if(d.neg()){if(firstOnly&&k)return -1;count++;}
   else if(!d.pos())return -1;
   for(int i=max(0,k-7);i<k;i++){
    if(at(i,k).zero())continue;
    R r=at(i,k)/d;
    for(int j=i;j<k;j++)add(i,j,-r*at(j,k));
   }
  }
  return count;
 }
};
R X(int l,int j,int m=0){
 if(l<max(j,m))return 0;
 int a=(l+1)*(l+1);
 return sqrt(rat((a-j*j)*(a-m*m),a*(2*l+1)*(2*l+3)));
}
// Spin-reflection even 3x3 block. The remaining block is a principal restriction.
int kInertia(R u,R E,int L,bool minus,bool only0,bool lift=false){
 auto ix=[](int l,int j){return l>=2?3*l-3+j:l+j;};
 Band H(3*L);
 R w=sq(u)+4*u, gap=sq(R(L)+rat(3,2))+sq(u)-4*u-E;
 if(!gap.pos())return -1;
 R loss=minus?sq(w)/gap:0;
 for(int l=0;l<=L;l++)for(int j=0;j<=min(l,2);j++){
   int i=ix(l,j);
   H.add(i,i,sq(R(l)+rat(1,2))+sq(u)*(1+sq(X(l,j))+sq(X(l-1,j)))-E-(l>=L-1?loss:R(0)));
   if(l+2<=L)H.add(i,ix(l+2,j),sq(u)*X(l,j)*X(l+1,j));
   if(j==2)continue;
   R coupl=u*(j?R(2):sqrt(R(12)));
   if(l<L)H.add(i,ix(l+1,j+1),coupl*sqrt(rat((l+j+1)*(l+j+2),(2*l+1)*(2*l+3))));
   if(l>=j+2)H.add(i,ix(l-1,j+1),-coupl*sqrt(rat((l-j)*(l-j-1),(2*l-1)*(2*l+1))));
 }
 if(lift)H.add(0,0,1000);
 return H.inertia(only0);
}
int kCount(R u,R e=0,int L=32){
 int i=kInertia(u,e,L,true,true);
 if(i==0)return 0;
 if(i==1&&kInertia(u,e,L,false,true)==1)return 1;
 return -1;
}
R eigen(R mu,int bits=155){
 return bisect(-1,1,bits,[&](R E){return kCount(mu,E,38);});
}
int cover(R a,R b,int n,int level=0){
 R m=mid((a+b)/2);
 if(kCount(hull(a,b),0,9)==n)return 1;
 check(level<18,"band subdivision "+m.str());
 return cover(a,m,n,level+1)+cover(m,b,n,level+1);
}
void band(){
 R lo=bisect(R("0.33"),R("0.35"),140,[](R m){return kCount(m);});
 R hi=bisect(R("2.41"),R("2.42"),140,[](R m){int n=kCount(m);return n<0?-1:1-n;});
 cout<<"KERR_LO "<<lo.str(39)<<"\nKERR_HI "<<hi.str(39)<<endl;
 check(kCount(R("0.33"),R("0.001"))==0&&kCount(R("2.42"),R("0.001"))==0,"concavity walls");
 int n=cover(0,R("0.33"),0)+cover(R("0.35"),R("2.41"),1)+cover(R("2.42"),4,0);
 // At most one negative direction in each edge box, by the monopole complement.
 for(R box:{hull(R("0.33"),R("0.35")),hull(R("2.41"),R("2.42"))}){
   // Test the complement by moving the monopole pivot up at the last step.
   check(kInertia(box,0,12,true,true,true)==0,"edge control");
 }
 cout<<"KERR_COVER "<<n<<" boxes"<<endl;
 for(R u:{R("0.30"),R("2.50"),R("2.30")}){
   R D=eigen(u);
   check((u<R(1)||u>R("2.42"))?D.pos():D.neg(),"outside test");
   cout<<"KERR_D "<<u<<" "<<D.str(36)<<endl;
 }
}
