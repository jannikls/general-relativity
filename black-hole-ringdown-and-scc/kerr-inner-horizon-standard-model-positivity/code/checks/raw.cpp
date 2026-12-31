// Reference uses only B,C arithmetic wrappers, the differential equation and two local bases.
// For the comparison side, compile once for each upstream API.
#ifdef GRAV
#include "gain/safe.h"
#else
#include "matter/jet.hpp"
#endif
// x=(r-r_h)/delta; Delta=delta^2 x(x-1). Indicial series for Y=Delta^s R_s.
Vec column(B a,B d,B s,B m,B w,B Q,int side,bool out){
 B delta=-2*side*d,r=1+side*d;
 B K[3]={(2*r*w-a*m)/delta,2*r*w,delta*w};
 C i(0,1),rho=out?s-i*K[0]:i*K[0];
 C pot[5];
 for(int j=0;j<3;j++){
  for(int l=0;l<3;l++) pot[j+l]=pot[j+l]+K[j]*K[l];
  pot[j]=pot[j]+i*s*K[j];pot[j+1]=pot[j+1]-2*i*s*K[j];
 }
 C U=4*i*s*w*r-Q+s*(s-1),V=4*i*s*w*delta;
 pot[1]=pot[1]-U;pot[2]=pot[2]+U-V;pot[3]=pot[3]+V;
 int A[5]={1,-2,1,0,0},L[5]={1,-3,2,0,0};
 C lin[5],con[5];
 for(int j=0;j<5;j++){
  C b=rho-j;
  lin[j]=A[j]*(2*b-1)+L[j]*(1-s);
  con[j]=A[j]*b*(b-1)+L[j]*(1-s)*b+pot[j];
 }
 require(has0(con[0].real())&&has0(con[0].imag()));
 // For n>N, |a_n-2a_(n-1)+a_(n-2)|<=eps*max(last four).
 // Bound the deviation of 1/(1+e0) from 1, using |2a1-a2|<=3*max.
 int N=1300;
 B e[5];for(int j=0;j<5;j++)e[j]=(bound(lin[j])+bound(con[j])/N)/N;
 B eps=(3*e[0]+e[1]+e[2]+e[3]+e[4])/(1-e[0]);
 require(e[0]<1 && eps<B(1)/8);
 vector<C> u(N+1);u[0]=C(1);
 C y(1),z=rho;B f=1;
 for(int n=1;n<=N;n++){
  C v;
  for(int j=1;j<=min(n,4);j++)v=v+(A[j]*n*n+lin[j]*n+con[j])*u[n-j];
  u[n]=-v/(n*n+lin[0]*n);
  f=f/2;y=y+f*u[n];z=z+f*u[n]*(n+rho);
 }
 // max of four absolute coefficients and four times last difference grows by <=3/2.
 B M=4*bound(u[N]-u[N-1]);for(int j=0;j<4;j++)M=large(M,bound(u[N-j]));
 B tail=3*M*f;
 C power=exp(-rho*log(B(2)));
 return {power*inflate(y,tail),2*power*inflate(z,tail*(N+4+bound(rho)))/delta};
}
C determinant(vector<vector<C>> a){
 if(!a.size())return C(1);
 C d;
 for(int j=0;j<(int)a.size();j++){
  auto b=a;b.erase(b.begin());for(auto& r:b)r.erase(r.begin()+j);
  d=d+(j%2?-1:1)*a[0][j]*determinant(b);
 }
 return d;
}
void probe(int J,int M,int Z,int kind){
 const int eta=J%2?-1:1;
 B s=B(J)/2,m=B(M)/2,z=B(Z)/100,a=2*z/(1+sqr(z)),d=sqrt(1-sqr(a)),kap=d/(2*(1-d));
 B w=kind==0?m/(4*z):m*z/2+kap*(kind==1?-B(1)/8:B(1)/7);
 B t=(w-m*z/2)/kap,L=4*w+t,c=a*w;
 require(w>0);
#ifdef GRAV
 B eig=angular(2,M/2,M/2,c,true).E;
#else
 spin2=J;
 B eig=angular(M,M,c,true).E;
#endif
 // Hold the real separation energy fixed across both calculations.
 B E=center(eig),Q=E+sqr(c)-2*m*c;
 Vec im=column(a,d,s,m,w,Q,-1,false),om=column(a,d,s,m,w,Q,-1,true);
 Vec ip=column(a,d,s,m,w,Q,1,false),op=column(a,d,s,m,w,Q,1,true);
 C det=wedge(im,om);
 C aa=wedge(ip,om)/det,ab=wedge(op,om)/det,ba=wedge(im,ip)/det,bb=wedge(im,op)/det;
 C cross=eta*ab*ba/(aa*bb-ab*ba);
 require(has0(cross.imag())&&radius(cross.real())<decimal("1e-32"));
 // -L on polynomials after removing the incoming eikonal.
 C I(0,1);vector<vector<C>> mat(J,vector<C>(J));
 for(int k=0;k<J;k++){
  mat[k][k]=C(Q-s*(s-1)-k*(k+1-2*s));
  if(k)mat[k-1][k]=2*k*(k-s)+2*I*k*(sqr(a)*w-a*m);
  if(k>1)mat[k-2][k]=C(-sqr(a)*k*(k-1));
  if(k+1<J)mat[k+1][k]=2*I*w*(k+1-J);
 }
 C F=determinant(mat);
 B X=PI()*L,Y=PI()*t;
#ifdef GRAV
 Kerr k(z);
 B prod=star(2,M/2,a,d,w,Q);
 B got=(rescaled(k,M/2,w,t,E)+1+exp(-8*PI()*w))/(-expm1(-2*X)*expm1(2*Y));
#else
 B prod=J==1?Q+B(1)/4:sqr(Q)+4*m*c-4*sqr(c);
 B got=mix(w,d,c,Q,m,t);
#endif
 require(has0(F.imag())&&has0(F.real()-prod)&&prod>0);
 B N=cross.real(),err=bound(got-N);
 B net=t*(N-1/(exp(2*Y)-eta));
 B T=(1+eta*N)*2*cosh(X-Y)-2*N*cosh(X+Y);
 B check=t*(-exp(-X)*T+exp(-2*X)*(exp(Y)+eta*exp(-Y)))/((1-eta*exp(-2*X))*(exp(Y)-eta*exp(-Y)));
 cout<<"J "<<J<<" M "<<M<<" z "<<z.str(6)<<" w "<<w.str(14)<<" E "<<E.str(17)
     <<" F "<<prod.str(14)<<" C12 "<<ab.real().str(12)<<" "<<ab.imag().str(12)
     <<" Nref "<<N.str(15)<<" Ncode "<<got.str(15)<<" err "<<err.str(5)
     <<" t(n-y) "<<net.str(13)<<endl;
 require(has0(got-N)&&err<decimal("1e-12")&&has0(check-net));
 if(eta<0)require(N>0&&N<1);
 else if(t*L<0)require(N< -1);else require(N>0);
 if(kind==0)require(L<0&&(eta<0?net>0:net<0));
}
int main(){
 bits=1536;
#ifdef GRAV
 for(int j:{4}){
#else
 for(int j:{1,2}){
#endif
  for(int z:{374,400,428})for(int kind=0;kind<3;kind++)probe(j,j,z,kind);
  probe(j,j+2,400,1);
 }
 cout<<"RAW PASS"<<endl;
}
