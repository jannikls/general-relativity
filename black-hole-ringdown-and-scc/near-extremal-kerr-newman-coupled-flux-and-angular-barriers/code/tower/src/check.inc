// Alternative finite-mode solution. Only the Taylor propagator, angular
// operators, asymptotic series, linear solver and GL rule come from the shared solver.
#include "coupr_head.inc"
using SY=Sys<C>;
using M=Mat<C>;
struct Out {R E[16]{},GU[16]{},dev=0,outer=0;};
static M product(const M&A,const M&B) {
 M D(A.n,B.m);
 for(int i=0;i<A.n;i++) for(int k=0;k<A.m;k++) for(int j=0;j<B.m;j++)
   D(i,j)+=A(i,k)*B(k,j);
 return D;
}
static M block(const M&A,int i,int j,int n,int m) {
 M B(n,m);
 for(int k=0;k<n;k++)for(int l=0;l<m;l++)B(k,l)=A(i+k,j+l);
 return B;
}
static M stack(const M&A,const M&B) {
 M D(A.n+B.n,A.m);
 std::copy(A.v.begin(),A.v.end(),D.v.begin());
 std::copy(B.v.begin(),B.v.end(),D.v.begin()+A.v.size()); return D;
}
static M join(const M&A,const M&B) {
 M D(A.n,A.m+B.m);
 for(int i=0;i<D.n;i++)for(int j=0;j<D.m;j++)D(i,j)=j<A.m?A(i,j):B(i,j-A.m);
 return D;
}
static M eye(int n){M E(n,n);for(int i=0;i<n;++i)E(i,i)=1;return E;}
// Reduce ill-conditioning of the incident map. H stores the same column
// operations applied to the original regular horizon basis.
static void reduce(M&Y,M&H,R weight) {
 int n=Y.m;
 for(int j=0;j<n;j++){
   for(int pass=0;pass<2;pass++)for(int i=0;i<j;i++){
     C t=0;
     for(int k=0;k<2*n;k++)t+=std::conj(Y(k,i))*Y(k,j)*(k<n?1:weight*weight);
     for(int k=0;k<2*n;k++)Y(k,j)-=t*Y(k,i);
     for(int k=0;k<H.n;k++)H(k,j)-=t*H(k,i);
   }
   R norm=0;
   for(int k=0;k<2*n;k++)norm+=std::norm(Y(k,j))*(k<n?1:weight*weight);
   R sc=1/std::sqrt(norm);
   for(int k=0;k<2*n;k++)Y(k,j)*=sc;
   for(int k=0;k<H.n;k++)H(k,j)*=sc;
 }
}
static R fact(int n){R a=1;for(int i=2;i<=n;++i)a*=i;return a;}
static R choose(int n,int k){return fact(n)/fact(k)/fact(n-k);}
static R jacobi(int l,int m,int s,R c) {
 int p=std::abs(m+s),q=std::abs(m-s),j=l-(p+q)/2;
 R v=0;
 for(int i=0;i<=j;i++)v+=choose(j+p,i)*choose(j+q,j-i)*std::pow((c-1)/2,j-i)*std::pow((c+1)/2,i);
 return v*std::sqrt((2*l+1)*fact(j)*fact(j+p+q)/fact(j+p)/fact(j+q)*std::pow((1-c)/2,p)*std::pow((1+c)/2,q));
}
static Out local(R a,R Q,int m,R w,int hi,const std::vector<R>&views){
 SY S(a,Q,m,w,1,hi,getenv("NT")?atoi(getenv("NT")):54);
 int u=S.n2,v=S.n1,n=u+v;
 R d=S.d.real(),rp=S.rp.real(),rm=S.rm.real(),ap=S.Ap.real(),am=S.Am.real();
 R q=w-m*a/ap,p=w-m*a/am,K=ap*q,J=am*p;
 R fp=1/(4*ap*(d*d+K*K)*q*q),fm=1/(4*am*(d*d+J*J)*p*p);
 R c2=q/p*std::expm1(-2*PI*K/d)/std::expm1(-2*PI*J/d);
 M E=eye(n),O(n,n),regular=stack(E,O),singular=stack(O,E);
 auto step=[&](const M&Y,C r,C dr,int kind){
   M A=block(Y,0,0,u,Y.m),B=block(Y,u,0,v,Y.m),D=block(Y,n,0,v,Y.m),F=block(Y,n+v,0,u,Y.m);
   S.run(A,B,D,F,r,dr,kind);
   return stack(stack(A,B),stack(D,F));
 };
 R h=std::min(d*R(.55),rm*strtold(getenv("CAP"),nullptr));
 auto horizon=[&](R r){return join(step(regular,r,I*h,1),step(singular,r,I*h,2));};
 M A=horizon(rp),B=horizon(rm);
 // All 2n columns continued together. The lower block normalizations
 // cancel in the map on regular amplitudes.
 M bridge=A;
 int count=std::max(12,(int)std::ceil(6*d/h));
 for(int i=0;i<count;i++)bridge=step(bridge,rp-2*d*i/count+I*h,-2*d/count,0);
 M link=SY::solve(B,bridge);
 M D=block(link,0,0,n,n),G=block(link,0,n,n,n);
 // Match at infinity. Outgoing columns propagated independently on return.
 M Y=block(A,0,0,2*n,n),H=E;
 R top=R(25)/w;
 std::vector<R> path{h};
 while(path.back()<top){
   R y=path.back();C r=rp+I*y;
   R next=std::min(top,y+std::min(R(.40)*y,R(8)/S.rate(r)));
   Y=step(Y,r,I*(next-y),0);
   reduce(Y,H,next);
   path.push_back(next);
 }
 M U,V;
 S.inf(rp+I*top,U,V);
 M incident=product(H,SY::solve(block(Y,0,0,n,n),stack(U,V)));
 M out=singular,unused;
 for(int i=(int)path.size()-1;i>0;i--){
   out=step(out,rp+I*path[i],I*(path[i-1]-path[i]),0);
   reduce(out,unused,path[i-1]);
 }
 M amp=SY::solve(A,out);
 M W=product(G,product(block(amp,n,0,n,n),SY::solve(block(amp,0,0,n,n),E)));
 M T=D;
 for(size_t i=0;i<T.v.size();i++)T.v[i]+=W.v[i];
 auto weight=[&](int i){return i<u?R(.25):Q*Q;};
 Out result;
 for(int i=0;i<n;++i)for(int j=0;j<n;++j)result.outer+=std::norm(incident(i,j))*weight(i)/weight(j)*4*w*w*w*q*fp;
 // Unitarity residual in the unit-flux basis, entry maximum
 for(int i=0;i<n;i++)for(int k=0;k<n;k++){
   C t=0; for(int j=0;j<n;j++)t+=std::conj(T(j,i))*T(j,k)*weight(j);
   result.dev=std::max(result.dev,std::abs(t*(fm/(fp*c2*std::sqrt(weight(i)*weight(k))))-R(i==k)));
 }
 // Compute density(D) - density(T) via the cross term with W=T-D,
 // to resolve the small high-frequency difference.
 M dmap=product(D,incident),wmap=product(W,incident);
 R scale=4*w*w*w*fm,ratio=p/q*std::expm1(-2*PI*J/d)/std::expm1(-2*PI*K/d);
 R z=-2*PI*K/d;
 for(size_t b=0;b<views.size();b++){
   R gd=0,delta=0;
   auto accum=[&](C g,C dw,R wt){
     gd+=wt*std::norm(g);
     delta+=wt*(std::norm(dw)+2*std::real(std::conj(g)*dw));
   };
   for(int j=0;j<n;j++){
     if(views[b]>1){
        for(int i=0;i<n;i++)accum(dmap(i,j),wmap(i,j),weight(i)/weight(j));
     } else for(int sign:{-1,1})for(int sp:{1,2}){
       C e=0,f=0;
       for(int i=(sp==2?0:u);i<(sp==2?u:n);i++){
          auto& L=sp==2?S.L2:S.L1; auto& P=sp==2?S.U2:S.U1;
          int row=sp==2?i:i-u;
          R val=0;
          for(int k=0;k<(int)L.size();k++)val+=P[k*L.size()+row]*jacobi(L[k],m,sp,sign*views[b]);
          e+=dmap(i,j)*val; f+=wmap(i,j)*val;
       }
       accum(e,f,weight(sp==2?0:u)/(2*weight(j)));
     }
   }
   result.GU[b]=scale*ratio*q*(gd+delta);
   result.E[b]=scale*p*p*(std::exp(z)*gd+delta)/std::expm1(z);
 }
 return result;
}
