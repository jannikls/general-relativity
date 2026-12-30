#include "real.hpp"
#include <flint/arb_poly.h>
// Coefficients in w. D1,D2 represent r*d/dr and r^2*d^2/dr^2.
V mul(const V& x,const V& y){
 arb_poly_t a,b,c;arb_poly_init(a);arb_poly_init(b);arb_poly_init(c);
 for(size_t i=0;i<x.size();i++)arb_poly_set_coeff_arb(a,i,x[i].a);
 for(size_t i=0;i<y.size();i++)arb_poly_set_coeff_arb(b,i,y[i].a);
 arb_poly_mul(c,a,b,prec);
 V z(x.size()+y.size()-1);
 for(size_t i=0;i<z.size();i++)arb_poly_get_coeff_arb(z[i].a,c,i);
 arb_poly_clear(a);arb_poly_clear(b);arb_poly_clear(c);return z;
}
V D1(V x,int k=1){
 for(int i=0;i<int(x.size());i++)x[i]=x[i]*(k==1?2*i:2*i*(2*i-1));
 return x;
}
V add(V x,const V& y){for(size_t i=0;i<x.size();i++)x[i]=x[i]+y[i];return x;}
R eval(const V& x,R w){R y;for(auto i=x.rbegin();i!=x.rend();i++)y=y*w+*i;return y;}
struct Field{V u,v,F,H;R z;};
struct Disk{
 int M,N,K,dim,last;
 bool em;
 R t,z0,omit;
 V f,h;
 Matrix transform;
 Disk(bool charged,int deg,int low,int width,string tol):M(deg),N(low),K(width),dim(2*M),last(4*M+4),em(charged),
 t(sq(charged?R(".98"):R(".9"))),z0("0.161205287117379896055260720166605950764681375"),omit(tol),f(M+1),h(M+1),transform(8,8){
  V c(M+1);c[0]=f[0]=1;
  for(int j=1;j<=M;j++){
   c[j]=(0-t)*c[j-1]/(2*j*(2*j-1));
   for(int k=1;k<=j;k++)f[j]=f[j]-c[k]*f[j-k];
  }
  V cos2=mul(c,c);cos2.resize(M+1);V twice=add(cos2,cos2);twice[0]=twice[0]-1;
  h=mul(cos2,twice);h.resize(M+1);
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)transform.put(i,j,cos(pi()*frac(i*(2*j+1),16))/(i?4:8));
 }
 // Input = (z or v_0, 2v_1, 2u_1, 4v_2,...). Output = (scalar,T1,B2,T2,...).
 Field field(const V& x,R a){
  V u(M+1),v(M+1),F=f,H=h;
  v[0]=em?x[0]:R(1);
  for(int j=1;j<=M;j++){
   v[j]=x[2*j-1]/(2*j);if(j<M)u[j]=x[2*j]/(2*j);
   F[j]=F[j]+a*u[j];
  }
  for(int j=0;j<=M;j++)H[j]=H[j]+a*v[j];
  return {u,v,F,H,em?z0:x[0]};
 }
 // Assemble divided residual from products of derivatives. The vacuum z column
 // is the quadratic part of the fourth order equation.
 V residual(const Field& s,R a,V* dz=nullptr){
  V b(last),sumF=add(s.F,f);
  R p=s.v[1]/t;b[0]=em?s.v[1]-t:48+32*a-3*s.z+12*p-2*a*sq(p);
  V x=add(mul(s.H,D1(s.u)),mul(s.v,D1(f))),y=add(mul(D1(s.H,2),s.u),mul(D1(s.v,2),f)),
    w=add(mul(s.H,s.u),mul(s.v,f));
  V l=add(mul(D1(sumF,2),s.u),mul(sumF,D1(s.u,2))),m=mul(D1(sumF),D1(s.u)),o=mul(sumF,s.u);
  for(int i=0;i<=2*M;i++){
   int k=2*i;
   if(i)b[k-1]=b[k-1]+x[i]+y[i]/(6*(k-1));
   b[k+1]=b[k+1]+t*((i<=M?s.u[i]:R(0))-w[i])/(3*(k+1));
   if(i){
    R r=3*t*(l[i]/2-2*m[i])/((k+1)*k*(k-1));
    b[k]=b[k]+s.z*r;if(dz)(*dz)[k]=(*dz)[k]+r;
   }
   R r=(0-3*sq(t))*o[i]/((k+3)*(k+2)*(k+1));
   b[k+2]=b[k+2]+s.z*r;if(dz)(*dz)[k+2]=(*dz)[k+2]+r;
   if(i<=M){
    if(i>1)b[k-2]=b[k-2]+k*s.v[i];
    if(i)b[k]=b[k]+20*t*s.v[i]/(k+1);
    b[k+2]=b[k+2]+64*sq(t)*s.v[i]/((k+3)*(k+2)*(k+1));
   }
  }
  return b;
 }
 V jac(const Field& s,R a,Matrix& J,int rows){
  V dz(last);V b=residual(s,a,em?nullptr:&dz);
  if(!em){dz[0]=-3;for(int i=0;i<rows;i++)J.put(i,0,dz[i]);}
  J.put(0,1,em?frac(1,2):(6-a*2*s.v[1]/t)/t);
  auto put=[&](int i,int j,const R& v){if(i<rows)J.inc(i,j,v);};
  for(int j=0;j<=M;j++){
   int d=2*j,col=d?d-1:0;
   R scale=d?frac(1,d):R(1);
   bool hv=em||j,fu=j&&j<M;
   if(hv){
    if(j>=2)put(d-2,col,1);
    if(j)put(d,col,20*t*scale/(d+1));
    put(d+2,col,64*sq(t)*scale/((d+1)*(d+2)*(d+3)));
   }
   if(fu)put(d+1,d,t*scale/(3*(d+1)));
   for(int i=0;i<=M&&2*(i+j)-1<rows;i++){
    int p=2*i,k=d+p;
    if(hv){
     R v=scale*s.F[i];
     if(k)put(k-1,col,v*(p+frac(d*(d-1),6*(k-1))));
     put(k+1,col,(0-t)*v/(3*(k+1)));
    }
    if(fu){
     R v=scale*s.H[i],y=3*s.z*t*scale*s.F[i];
     put(k-1,d,v*(d+frac(p*(p-1),6*(k-1))));
     put(k+1,d,(0-t)*v/(3*(k+1)));
     put(k,d,y*(d*(d-1)+p*(p-1)-4*d*p)/((k+1)*k*(k-1)));
     put(k+2,d,(0-2*t)*y/((k+3)*(k+2)*(k+1)));
    }
   }
  }
  return b;
 }
 V solve(V x,R a,int n){
  while(n--){
   Matrix J(dim,dim),b(dim,1),y(dim,1);
   V res=jac(field(x,a),a,J,dim);
   for(int i=0;i<dim;i++)b.put(i,0,res[i]);
   check(arb_mat_approx_solve(y.mat,J.mat,b.mat,prec),"proposal");
   for(int i=0;i<dim;i++)x[i]=center(x[i]-y.get(i,0));
  }
  return x;
 }
 // Factor the proposed H at an estimated pole. Expand (w-p)^(-1) in negative
 // powers and the reciprocal quotient in positive powers. Verify the product.
 pair<R,R> tails(const Field& s){
  V H=s.H;for(auto& x:H)x=center(x);
  R p=frac(3,4);
  for(int i=0;i<6;i++)p=center(p-2*p*eval(H,p)/eval(D1(H),p));
  V quotient(M),inv(2*K+1),neg(K),P(2*K+1);
  quotient[M-1]=H[M];
  for(int j=M-1;j>0;j--)quotient[j-1]=center(H[j]+p*quotient[j]);
  inv[0]=center(1/quotient[0]);neg[0]=1;
  for(int j=1;j<=2*K;j++){
   for(int i=1;i<=min(j,M-1);i++)inv[j]=inv[j]-quotient[i]*inv[j-i];
   inv[j]=center(inv[j]/quotient[0]);
   if(j<K)neg[j]=center(neg[j-1]*p);
  }
  for(int j=-K;j<=K;j++){
   for(int i=max(1,-j);i<=K;i++)P[j+K]=P[j+K]+neg[i-1]*inv[j+i];
   P[j+K]=center(P[j+K]);
  }
  V err=mul(P,s.H);err[K]=err[K]-1;
  R A=norm(P),f0=norm(s.F)+omit,f1=norm(D1(s.F))+omit;
  int k=2*(N+1-K),b=2*(N+1);
  R tr=t*(1+norm(s.H)+omit)/(3*k*(k-1));
  for(int i=1;i<=M;i++)tr=tr+sup(s.H[i])*frac(2*i*(2*i-1),6*k*(k+2*i-1));
  R cross=6*sup(s.z)*t*f0*(1+t/sq(R(k)))/(k*k-1);
  R g=norm(err)+A*(tr+cross);
  R j=f1/b+f0/6+t*f0/(3*b*(b-1))+20*t/(b*(b+1))+64*sq(t)/(b*(b+1)*(b+2)*(b+3));
  return {bigger(g,j),bigger(A,1)};
 }
 void validate(int id,const V& left,const V& middle,const V& right,R a,R half,R rad){
  V lin(dim),quad(dim);
  for(int j=0;j<dim;j++){
   lin[j]=(right[j]-left[j])/2;quad[j]=(left[j]+right[j])/2-middle[j];
  }
  auto at=[&](R x){
   V v=middle;
   for(int j=0;j<dim;j++)v[j]=v[j]+x*(lin[j]+x*quad[j]);
   return v;
  };
  Matrix samples(8,last),coeff(8,last);
  for(int k=0;k<8;k++){
   R x=cos(pi()*frac(2*k+1,16)),param=a+half*x;
   V y=residual(field(at(x),param),param);
   for(int i=0;i<last;i++)samples.put(k,i,y[i]);
  }
  arb_mat_mul(coeff.mat,transform.mat,samples.mat,prec);
  R Y=omit;
  for(int i=0;i<8;i++)for(int j=0;j<last;j++)Y=Y+sup(coeff.get(i,j));
  R param=grow(a,half);
  auto s=field(at(grow(0,1)),param);
  check(sup(param)<frac(1,2)&&s.z>0&&s.z<(em?1:14)&&norm(s.F)<R("2.95")&&norm(s.u)+norm(s.v)<(em?500:20),"norm");
  R extra=rad+omit;
  V der(M);
  for(int j=0;j<M;j++)der[j]=(j+1)*s.H[j+1];
  for(int j=0;j<108;j++){
   R w=span(frac(j,128),frac(j+1,128));
   check(eval(der,w)+extra<0&&eval(s.F,w)>extra,"axis panel");
  }
  check(eval(s.H,frac(108,128))+extra<0&&s.H[0]>extra,"axis bracket");
  R force=1;
  if(em){
   R v=grow(s.v[0],rad);
   force=(48-3*s.z+32*param*v)*v+12-2*param;
   check(force>0,"source");
  }
  auto h=tails(s);
  int cols=2*N;
  Matrix J(dim,dim),A(dim,dim),B(dim,cols),Jall(last,dim),prod(last,cols);
  jac(field(middle,a),a,J,dim);
  check(arb_mat_approx_inv(A.mat,J.mat,prec),"inverse");
  for(int j=0;j<cols;j++)for(int i=0;i<dim;i++)B.put(i,j,center(A.get(i,j)));
  jac(s,param,Jall,last);
  arb_mat_mul(prod.mat,Jall.mat,B.mat,prec);
  R defect=h.first,bound=h.second;
  for(int j=0;j<cols;j++){
   R total,length;
   for(int i=0;i<last;i++)total=total+sup(prod.get(i,j)-(i==j?1:0));
   for(int i=0;i<dim;i++)length=length+sup(B.get(i,j));
   defect=bigger(defect,total);bound=bigger(bound,length);
  }
  defect=defect+bound*omit;
  R score=defect+bound*(Y/rad+(em?3:40)*rad);
  cout<<(em?"CH":"VA")<<" "<<id<<" "<<h.first.str(8)<<" "<<defect.str(8)<<" "<<bound.str(8)<<" "<<Y.str(8)<<" "<<score.str(9)<<" "<<force.str(7)<<endl;
  check(score<1,"inclusion");
 }
 void charges(V x,R a,R pad){
  Field s=field(x,a);R delta=pad+omit;
  V der(M);
  for(int i=1;i<=M;i++)der[i-1]=i*s.H[i];
  R w=frac(4,5);
  for(int i=0;i<10;i++)w=center(w-eval(s.H,w)/eval(der,w));
  check(eval(s.H,w-4*delta)>delta&&eval(s.H,w+4*delta)+delta<0&&w>0&&w<frac(4,5),"pole");
  w=grow(w,4*delta);
  R r=sqrt(w*t),k=(0-2*r)*grow(eval(der,w),delta)/t;
  R H0=grow(s.H[0],delta);
  R e2=(3*s.z*(1-H0)+2*(sq(1-4*H0)-sq(a-3)))/3;
  R Q=sqrt(e2)*sin(2*r)/k;
  check(k>0&&norm(s.F)<3&&norm(der)<100&&norm(s.H)<100,"charge norms");
  auto integral=[&](V x){
   R sum=0,power=r;for(int i=0;i<int(x.size());i++){sum=sum+x[i]*power/(2*i+1);power=power*w;}return sum;
  };
  V sqder=mul(der,der);sqder.insert(sqder.begin(),R(0));
  R G=2*s.z*integral(mul(mul(s.F,s.H),s.F))+frac(32,3)*(integral(s.H)-4*integral(mul(s.H,s.H)))+frac(80,3)*integral(sqder)/t;
  R J=(grow(G,30000*delta)+e2*(r-sin(4*r)/4))/sq(k);
  R mass2=(sq(Q)+sqrt(sq(sq(Q))+4*sq(J)))/2;
  cout<<"POLE "<<r.str(36)<<" "<<k.str(36)<<" "<<e2.str(36)<<" "<<Q.str(36)<<" "<<J.str(36)<<endl;
  cout<<"TIP "<<(J/mass2).str(37)<<" "<<sqrt(mass2/2).str(37)<<endl;
 }
};
int main(int argc,char**argv){
 try{
  prec=stoi(argv[1]);flint_set_num_threads(1);cout<<"FLINT "<<flint_version<<endl;
  Disk vac(false,78,56,28,"1e-24"),maxw(true,62,45,23,"1e-14"),fine(true,128,78,41,"1e-37");
  V x(vac.dim);x[0]=13;x=vac.solve(x,0,5);
  R r("2e-20");
  vac.validate(-1,x,x,x,0,0,r);
  cout<<"KERR "<<sqrt(grow(x[0],r)).str(25)<<endl;
  r=R("5e-5");
  for(int i=0;i<88;i++){
   R d=frac(-1,400),a=(2*i+1)*d;
   V m=vac.solve(x,a,3),y=vac.solve(m,a+d,3);
   vac.validate(i,x,m,y,a,d,r);
   R z=grow(y[0],r),S=48+64*(a+d)-3*z,c= (a+d)*grow(y[1],r)/(2*vac.t)-3;
   cout<<"VACEND "<<i<<" "<<sqrt(z).str(12)<<" "<<S.str(9)<<" "<<c.str(10)<<endl;
   check(c<0&&S.sign()==(i<82?1:-1),"branch");
   x=y;
  }
  x=maxw.solve(V(maxw.dim),0,2);
  R end("0.492594702921487117533264442325377975164330156"),d=end/320;
  for(int i=0;i<160;i++){
   R a=(2*i+1)*d;
   V m=maxw.solve(x,a,2),y=maxw.solve(m,a+d,2);
   maxw.validate(i,x,m,y,a,d,R(".0003"));
   x=y;
  }
  x.resize(fine.dim);
  V y=fine.solve(x,end,5);
  R gap;
  for(int i=0;i<fine.dim;i++)gap=gap+sup(y[i]-x[i]);
  R pad("1e-34");
  check(gap+pad<R(".0003"),"join balls");
  cout<<"NEST "<<gap.str(10)<<endl;
  fine.validate(-1,y,y,y,end,0,pad);fine.charges(y,end,pad);
  cout<<"DONE"<<endl;
 }catch(exception&x){cerr<<"FAIL "<<x.what()<<endl;return 1;}
 flint_cleanup();
}
