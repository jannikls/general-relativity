#include "ellipses.hpp"
#include "realnode.hpp"
#include "../src2/budget.hpp"
// Bound analytic-surrogate differences by interpolating the unphased amplitude
// at real e nodes. Per-beta certificate has an absolute and a linear term.
A leb(int n){return up(1+2*log(A(n))/pi());}
A truncation(A M,A rho,int n){return up(4*M*pow(rho,1-n)/(rho-1));}
struct Cost{A c,abs;};
int main(int argc,char**argv){
 init(argc,argv);setbuf(stdout,nullptr);jetcheck();
 int j0=argc>3?atoi(argv[3]):0,j1=argc>4?atoi(argv[4]):20;
 A p1=q(185,100000),e1=q(1,20000000);
 for(int j=j0;j<j1;j++){
  A m[3]={0,0,0};vector<A> tab(3*ns);
  parallel(3*ns,[&](int i){tab[i]=ellipse(j,i/ns,i%ns);});
  for(int i=0;i<3*ns;i++)m[i/ns]=hi(m[i/ns],tab[i]);
  A rho[3]={8,q(5,2),400};
  int n[3]={10,20,4};A tr=0;
  for(int k=2;k>=0;k--){
   A c=m[k]*501; // Cauchy, per epsilon, 1/(2(.001-e1))
   while(!(truncation(c,rho[k],n[k])<A(ck[j])/600))n[k]++;
  }
  int nb=n[0],nT=n[1],np=n[2],ne=6;
  A L=leb(nb)*leb(nT)*leb(np);
  tr=up(501*(truncation(m[0],rho[0],nb)*leb(nT)*leb(np)+truncation(m[1],rho[1],nT)*leb(np)+truncation(m[2],rho[2],np)));
  check(m[0]<pow(A(10),36),"initial error scaling");
  while(!(2*truncation(m[0],78000,ne)*L<pow(A(10),-9)))ne++;
  printf("beta %d ellipses ",j-6);for(auto&v:m){v.print(6);printf(" ");}printf("orders %d %d %d %d\n",nb,nT,np,ne);
  vector<A> es(ne),bs(nb),ts(nT),ps(np),cosines(ne*ne);
  for(int i=0;i<ne;i++){es[i]=e1*(1+node(i,ne))/2;for(int l=1;l<ne;l++)cosines[l*ne+i]=2*cospi(q((2*i+1)*l,2*ne))/ne;}
  for(int i=0;i<nb;i++)bs[i]=q(2*j-11,2)+node(i,nb)/2;
  for(int i=0;i<nT;i++)ts[i]=q(3,2)*node(i,nT);
  for(int i=0;i<np;i++)ps[i]=p1*(1+node(i,np))/2;
  int N=nb*nT*np;vector<Cost> costs(N);
  parallel(N,[&](int id){
   int a=id/(nT*np),b=(id/np)%nT,c=id%np;
   vector<Z> mids(ne);A C=0,rad=0;
   for(int i=0;i<ne;i++){
    Z value=sample(ps[c],ts[b],bs[a],es[i]);mids[i]=Z(mid(value.re()),mid(value.im()));
    rad=hi(rad,ab(value-mids[i]));
   }
   for(int l=1;l<ne;l++){
    Z coef=0;for(int i=0;i<ne;i++)acb_addmul_arb(coef.a,mids[i].a,cosines[l*ne+i].a,prec);
    C=C+l*l*ab(coef)/e1; // derivative in epsilon
   }
   costs[id]={up(C),up(rad)};
  });
  A C=0,rad=0;for(auto&r:costs){C=hi(C,r.c);rad=hi(rad,r.abs);}
  A result=up(C*L+tr);
  A absErr=up(2*(leb(ne)*(rad+pow(A(10),-20))+truncation(m[0],78000,ne))*L+pow(A(10),-19));
  printf("cert %d points %d node ",j-6,N*ne);C.print(9);printf(" interpolation ");tr.print(8);printf(" C ");result.print(10);printf(" ceiling %d absolute ",ck[j]);absErr.print(8);
  puts(result<ck[j]&&absErr<pow(A(10),-6)?" PASS":" FAIL");
 }
}
