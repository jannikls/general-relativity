// Independent monodromy transport in x=(r-1)/d. Only the comparison calls
// the submitted real-node solver. Use its small Arb wrapper to share types.
#include "safe.h"
using Pair=array<C,2>;
using Matrix=array<Pair,2>;
C I(B(0),B(1));
Matrix advance(C x,C h,B d,B a,int m,B w,B Q){
 C r=1+d*x, A=sqr(x)-1;
 C B0=6*x+2*I*((sqr(r)+sqr(a))*w-m*a)/d;
 C B1=6+4*I*w*r, B2=2*I*w*d, C0=10*I*w*r-Q+6, C1=10*I*w*d;
 // Enclose a local fundamental matrix in (H,H_x), by Taylor expansion.
 // j >= N-1: the coefficients times 1, 2, 4 have sum <= 1/2.
 int N=bits/2+32;
 B j=N-1,H=bound(h);
 B ratio=(H*(2*bound(x)+bound(B0)/j)+2*sqr(H)*(1+bound(B1)/j+bound(C0)/sqr(j))
       +4*powi(H,3)*(bound(B2)/j+bound(C1)/sqr(j)))/floorMag(A);
 require(ratio<B(1)/2);
 Matrix M;
 for(int col=0;col<2;col++){
  C prev,cur(B(1-col)),nxt=h*col,U=cur+nxt,V=nxt;
  for(int k=0;k<N-1;k++){
   C t=-h*((k+1)*(2*k*x+B0)*nxt+h*((k*(k-1)+k*B1+C0)*cur+h*((k-1)*B2+C1)*prev))/(A*((k+2)*(k+1)));
   U=U+t;V=V+(k+2)*t;prev=cur;cur=nxt;nxt=t;
  }
  B err=large(bound(nxt),large(bound(cur)/2,bound(prev)/4));
  M[0][col]=inflate(U,err);M[1][col]=inflate(V,(N+2)*err)/h;
 }
 return M;
}
C trace(B d,B a,int m,B w,B Q){
 vector<C> path={C(2,-2),C(2,2),C(-2,2),C(-2,-2),C(2,-2)};
 Matrix M{}; M[0][0]=M[1][1]=C(B(1));
 for(int side=0;side<4;side++){
  int n=32;
  C h=(path[side+1]-path[side])/n;
  for(int j=0;j<n;j++){
   Matrix L=advance(path[side]+j*h,h,d,a,m,w,Q), P;
   for(int r=0;r<2;r++)for(int s=0;s<2;s++)P[r][s]=L[r][0]*M[0][s]+L[r][1]*M[1][s];
   M=P;
  }
 }
 return -(M[0][0]+M[1][1])*exp(-8*PI()*w);
}
#include "mst.hpp"
int main(){
 for(int p:{256,512}){
  bits=p;for(int m:{0,1,2})for(int j:{3,10})mst(m==0?B(6):m==1?B(27)/5:B(3)+sqrt(B(8)),m,B(j)/100);
  bits=p;
  for(int i=0;i<7;i++){
   B z=i==0?B(6):i==1?B(27)/5:B(3)+sqrt(B(8));
   Kerr k(z);
   int m=vector<int>{0,1,2,2,2,2,3}[i];
   B w=B(vector<int>{4,12,1,5,50,62,20}[i])/10;
   B E=i==1?B(12):i==6?B(13):B(6);
   B t=(w-m*z/2)/k.h, c=k.a*w;
   B expected=rescaled(k,m,w,t,E);
   C actual=trace(k.d,k.a,m,w,E+sqr(c)-2*m*c);
   cout<<"P "<<p<<" test "<<i<<" m "<<m<<" omega "<<w.str(6)
       <<" p "<<(w-m*k.u).str(6)<<" q "<<(w-m*k.o).str(6)
       <<" Frobenius "<<expected.str(24)<<" loop "<<actual.real().str(24)<<" imag "<<actual.imag().str(5)<<endl;
   require(has0(actual.imag())&&has0(actual.real()-expected));
   require(bound(actual.imag())<decimal("1e-14")&&radius(actual.real())<decimal("1e-14")&&radius(expected)<decimal("1e-12"));
  }
 }
 cout<<"PASS signed trace, independent separation energies, both precisions"<<endl;
}
