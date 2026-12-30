namespace ghost {
struct Term {int zero,slot,x,s,q,h,c;};
const Term koszul[]={
#include "frame.inc"
};
// m=0 and the three coefficients in (m-2), after clearing a positive denominator.
bool rows(B x,B s){
 B M[4][16]{},X[7],S[9];X[0]=S[0]=1;
 for(int k=1;k<7;k++)X[k]=X[k-1]*x;
 for(int k=1;k<9;k++)S[k]=S[k-1]*s;
 for(auto t:koszul)if(!t.h){
    auto &b=M[t.zero?3:t.q][t.slot];b=b+t.c*X[t.x]*S[t.s];
 }
 for(auto &mat:M)for(int i=0;i<4;i++){
    B u=mat[5*i];for(int j=0;j<4;j++)if(i!=j)u=u+absb(mat[4*i+j]);
    if(u.sign()!=-1)return false;
 }
 return true;
}
int mesh(B l,B r,B a,B b,int dep=0){
 if(rows(span(l,r),span(a,b)))return 1;
 insist(dep<23,"dominance "+l.show(5)+" "+a.show(5));
 B mid=point((l+r)/2),s=point((a+b)/2);
 return dep%2?mesh(l,r,a,s,dep+1)+mesh(l,r,s,b,dep+1):mesh(l,mid,a,b,dep+1)+mesh(mid,r,a,b,dep+1);
}
struct P{
 B v,u,w;
 P(long k=0):v(k){}
 P(B x,B y=0,B z=0):v(x),u(y),w(z){}
 friend P operator+(P a,P b){return {a.v+b.v,a.u+b.u,a.w+b.w};}
 friend P operator-(P a,P b){return {a.v-b.v,a.u-b.u,a.w-b.w};}
 friend P operator*(P a,P b){return {a.v*b.v,a.u*b.v+a.v*b.u,a.w*b.v+a.u*b.u+a.v*b.w};}
 friend P operator/(P a,P b){B x=a.v/b.v,y=(a.u-x*b.u)/b.v;return {x,y,(a.w-y*b.u-x*b.w)/b.v};}
 B norm()const{return absb(v)+absb(u)/64+absb(w)/4096;}
 P fat(B e)const{return {widen(v,e),widen(u,64*e),widen(w,4096*e)};}
};
using Row=array<P,4>;using Mat=array<Row,4>;
P det(const Mat&A,int i=0,int mask=15){
 if(!mask)return 1;
 int sign=1;P r;
 for(int j=0;j<4;j++)if(mask&(1<<j)){
   r=r+sign*A[i][j]*det(A,i+1,mask^(1<<j));sign=-sign;
 }
 return r;
}
// Form the Taylor numerator by collecting integer coefficients *before*
// inserting spin. Parameter is either spin or h minus 1/2.
array<P,2> pole(B spin,int m,int N,bool eta=false){
 long vals[7][16][9][3]={};
 for(auto t:koszul)if(!t.zero){
    int bin=1;
    for(int k=0;k<=t.x;k++){
       vals[k][t.slot][t.s][t.h]+=long(t.c)*bin*(t.q==0?1:t.q==1?m-2:(m-2)*(m-2));
       bin=bin*(k-t.x)/(k+1);
    }
 }
 P s(spin,eta?0:1),R=1+s*s,t=s*s/R;
 P powers[9];powers[0]=1/(4*R*R*R*R);for(int k=1;k<9;k++)powers[k]=s*powers[k-1];
 const B rho=B(3)/2;
 Mat num[7]{}; B L=0;
 for(int k=0;k<=6;k++)for(int j=0;j<16;j++){
    P v=0;
    for(int l=0;l<=8;l++){
       auto *a=vals[k][j][l];
       v=v+powers[l]*P(B(a[0]),eta?a[1]:0,eta?a[2]:0);
    }
    num[k][j/4][j%4]=v; L=L+v.norm()*ipow(rho,k);
 }
 // Absolute l1 norm of the entire potential series on radius rho.
 B g=t.norm()*(2*rho+sq(rho)),M=L/sq(1-g);
 int k0=10;
 insist(g<1,"pole disk");
 while(!(rho*(1+B(2*m+1)/k0+M/(k0*k0))<2))k0++;
 insist(k0<N-15,"slow pole induction "+to_string(k0));
 // Build the Taylor kernel explicitly. The equation uses its convolution with f.
 vector<Mat> V(N);
 for(int n=0;n<N;n++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){
    P u=n<=6?num[n][i][j]:P(0);
    if(n>=1)u=u+4*t*V[n-1][i][j];
    if(n>=2)u=u-(2*t+4*t*t)*V[n-2][i][j];
    if(n>=3)u=u+4*t*t*V[n-3][i][j];
    if(n>=4)u=u-t*t*V[n-4][i][j];
    V[n][i][j]=u;
 }
 Mat even{},odd{};int shift[4]={0,0,1,-1};
 for(int col=0;col<4;col++){
    vector<Row> y(N);y[0][col]=1;
    Row F{},D{};B C=0;
    for(int n=0;n<N;n++)for(int i=0;i<4;i++){
       F[i]=F[i]+y[n][i];D[i]=D[i]+n*y[n][i];
       if(n<=k0)C=C+ipow(rho,n)*y[n][i].norm();
       if(n+1==N)continue;
       P conv=0;
       for(int l=0;l<=n;l++)for(int j=0;j<4;j++)conv=conv+V[l][i][j]*y[n-l][j];
       y[n+1][i]=(n*(n+2*m+1)*y[n][i]-conv)/(2*(n+1)*(n+m+1+shift[i]));
    }
    B tail=3*C/ipow(rho,N);
    for(int i=0;i<4;i++){F[i]=F[i].fat(tail);D[i]=D[i].fat((N+2)*tail);}
    for(int i=0;i<2;i++){even[i][col]=D[i];odd[i][col]=F[i];}
    even[2][col]=F[2]+F[3];even[3][col]=D[2]-D[3];
    odd[2][col]=F[2]-F[3];odd[3][col]=D[2]+D[3];
 }
 return {det(even),det(odd)};
}
int cover(B a,B b,int depth=0){
 if(depth>=3){
    auto y=pole(span(a,b),1,68);
    if(0<y[1].v&&(y[0].v<0||0<y[0].u))return 1;
 }
 insist(depth<16,"ghost cover");B x=point((a+b)/2);
 return cover(a,x,depth+1)+cover(x,b,depth+1);
}
}
void gauge(B physical){
 cout<<"DOMINANCE "<<ghost::mesh(-1,1,0,B(1)/4)<<endl;
 B a=decimal("0.2421809544"),b=decimal("0.2421809546");
 auto x=ghost::pole(a,1,115),y=ghost::pole(b,1,115);
 cout<<"GHOST_SIGNS "<<x[0].v.show(15)<<" "<<y[0].v.show(15)<<endl;
 insist(x[0].v<0&&0<y[0].v,"vector onset");
 auto h=ghost::pole(span(a,b),1,115,true)[0];
 cout<<"GHOST_H2 "<<h.w.show(13)<<" LINEAR "<<h.u.show(5)<<endl;
 insist(0<h.w&&arb_contains_zero(h.u.a),"curvature");
 auto z=ghost::pole(physical,2,146);
 cout<<"SAME_M "<<z[0].v.show(15)<<" "<<z[1].v.show(15)<<endl;
 insist(z[0].v<0&&0<z[1].v,"m2");
 cout<<"GHOST_COVER "<<ghost::cover(0,b)<<endl;
}
