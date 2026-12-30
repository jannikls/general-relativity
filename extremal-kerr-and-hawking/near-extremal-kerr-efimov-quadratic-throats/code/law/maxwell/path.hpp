
// Equatorial power series on |r|<0.98 for the charged equations.
// Columns are v0, 2j u_j, 2j v_j. Rows v1=t, trace, B1.  NHEK removed exactly.
using V=vector<B>;
constexpr int D=2*M,L=2*M+2;
struct Matrix{
 arb_mat_t x;
 Matrix(int n,int m){arb_mat_init(x,n,m);}
 ~Matrix(){arb_mat_clear(x);}
 Matrix(const Matrix&)=delete;
 arb_ptr at(int i,int j){return arb_mat_entry(x,i,j);}
 void add(int i,int j,B a){if(i<arb_mat_nrows(x)) arb_add(at(i,j),at(i,j),a.x,bits);}
 B val(int i,int j){B v;arb_set(v.x,at(i,j));return v;}
};
B upper(B x){B y;arb_get_ubound_arf(arb_midref(y.x),x.x,bits);return y;}
B maxb(B a,B b){return upper(a)>upper(b)?upper(a):upper(b);}
B sum(const V&x){B r;for(auto&a:x)r=r+magb(a);return r;}
B t,target;V f,h;
void setup(){
 t=rat(2401,2500);f=h=V(M+1);f[0]=h[0]=1;
 V c=f;B a=1,b=1;
 for(int i=1;i<=M;i++){
  B q=-t/((2*i)*(2*i-1));a=4*q*a;b=16*q*b;h[i]=a/2+b/4;c[i]=c[i-1]*q;
  for(int j=1;j<=i;j++)f[i]=f[i]-c[j]*f[i-j];
 }
}
struct State{
 V u,v,F,H;
 B z;
 State(const V&x,B a):u(M+1),v(M+1),F(f),H(h),z(target){
  v[0]=x[0];
  for(int i=1;i<=M;i++){
   if(i<M)u[i]=x[i]/(2*i);
   v[i]=x[M-1+i]/(2*i);
  }
  for(int i=0;i<=M;i++){F[i]=F[i]+a*u[i];H[i]=H[i]+a*v[i];}
 }
};
// rows beyond M are stored separately but retained for the defect test
int tr(int j){return j<=M?j:D+j-M-1;}
int ba(int j){return j<=M?M+j-1:D+L-M+j-M-1;}
constexpr int rows=D+2*(L-M);
V eval(const V&x,B a,Matrix* A=nullptr,int limit=L){
 State s(x,a);auto&u=s.u;auto&v=s.v;auto&F=s.F;auto&H=s.H;B z=s.z;
 V r(rows);r[0]=v[1]-t;
 if(A)A->add(0,M,rat(1,2));
 for(int n=1;n<=limit;n++){
  int l=2*n,rr=tr(n);
  B b=rat(1,6*(l-1)),e=2*t*b;
  if(n<=M+1){r[rr]=e*u[n-1];if(A&&n>1&&n<=M)A->add(rr,n-1,e/(l-2));}
  B weight;
  if(n>=2){
   weight=rat(1,(l-1)*(l-2)*(l-3));int o=ba(n);
   if(n<=M){r[o]=(l*v[n]);if(A)A->add(o,M+n-1,1);}
   if(n-1<=M){B g=20*t/ (l-1);r[o]=r[o]+g*v[n-1];if(A)A->add(o,M+n-2,g/(l-2));}
   if(n-2<=M){B g=64*t*t*weight;r[o]=r[o]+g*v[n-2];if(A&&n>2)A->add(o,M+n-3,g/(l-4));if(A&&n==2)A->add(o,0,g);}
  }
  for(int k=0;k<=2;k++)for(int i=max(0,n-k-M);i<=min(n-k,M);i++){
   int j=n-k-i;
   if(k<2){
    B g=k==0?B(2*j)+(2*i)*(2*i-1)*b:-e;
    r[rr]=r[rr]+g*(H[i]*u[j]+v[i]*f[j]);
    if(A&&j>0&&j<M)A->add(rr,j,g*H[i]/(2*j));
    if(A)A->add(rr,i==0?0:M+i-1,g*F[j]/(i==0?1:2*i));
   }
   if(k>0&&n>=2){
    int o=ba(n);
    B g=3*t*weight*(k==2?-t:B((2*j)*(2*j-1)-8*i*j));
    B y=g*(F[i]*u[j]+u[i]*f[j]);
    r[o]=r[o]+z*y;
    if(A){

     if(j>0&&j<M)A->add(o,j,z*g*F[i]/(2*j));
     if(i>0&&i<M)A->add(o,i,z*g*F[j]/(2*i));
    }
   }
  }
 }
 return r;
}
V polish(V x,B a,int its){
 Matrix b(D,1),y(D,1);
 for(int k=0;k<its;k++){
  Matrix A(D,D);V r=eval(x,a,&A,M);
  for(int i=0;i<D;i++)arb_set(b.at(i,0),r[i].x);
  need(arb_mat_approx_solve(y.x,A.x,b.x,bits),"seed");
  for(int i=0;i<D;i++)x[i]=mid(x[i]-y.val(i,0));
 }
 return x;
}
B normW(V p,int d){
 B r;for(int i=0;i<=M;i++)r=r+magb(p[i])*(d==0?1:2*i);
 return upper(r)+B(allowance);
}
// Bound high columns by a finite Laurent parametrix.
pair<B,B> high(State&s){
 Matrix T(2*K+1,2*K+1),y(2*K+1,1),b(2*K+1,1);
 b.add(K-1,0,1);
 for(int i=0;i<=2*K;i++)for(int j=0;j<=min(2*K,i+1);j++)T.add(i,j,s.H[i+1-j]);
 need(arb_mat_approx_solve(y.x,T.x,b.x,bits),"Laurent");
 V defect(M+2*K+1);defect[K]=-1;B P;
 for(int j=0;j<=2*K;j++){
  B c=mid(y.val(j,0));P=P+magb(c);
  for(int i=0;i<=M;i++)defect[i+j]=defect[i+j]+c*s.H[i];
 }
 B f0=normW(s.F,0),f1=normW(s.F,1),h0=normW(s.H,0),h1=normW(s.H,1);
 int k=2*(N+1-K),j=2*(N+1);
 B low=t*(1+h0)/(3*k*(k-1));
 for(int i=1;i<=M;i++)low=low+magb(s.H[i])*rat(2*i*(2*i-1),6*k*(k+2*i-1));
 // The symmetric quadratic form in G has coefficient bounded by
 // 2*(2n-2)^2, plus the delayed product with coefficient 2t.
 B bg=3*magb(s.z)*t*f0*(rat(2*k,(k+1)*(k-1))+2*t/((k+1)*k*(k-1)))/k;
 B u=sum(defect)+P*(low+bg);
 B v=f1/j+f0/6+t*f0/(3*j*(j-1))+20*t/((j+1)*j)+64*t*t/((j+1)*(j+2)*(j+3)*j);
 return {maxb(u,v),maxb(1,P)};
}
// 3-point predictor on [-1,1]. Substitution yields degree at most seven.
struct Path{
 V p,q,r;
 B a,d;
 Path(V left,V center,V right,B a,B d):p(center),q(D),r(D),a(a),d(d){
  for(int i=0;i<D;i++){q[i]=(left[i]-right[i])/2;r[i]=(left[i]+right[i])/2-p[i];}
 }
 V at(B z){V w=p;for(int i=0;i<D;i++)w[i]=w[i]+z*(q[i]+z*r[i]);return w;}
 B residual(){
  Matrix Vd(8,8),R(8,rows),C(8,rows);
  for(int j=0;j<8;j++){
   B z=rat(2*j-7,7),power=1;
   for(int i=0;i<8;i++){Vd.add(j,i,power);power=power*z;}
   V y=eval(at(z),a+d*z);
   for(int i=0;i<rows;i++)R.add(j,i,y[i]);
  }
  need(arb_mat_solve(C.x,Vd.x,R.x,bits),"interpolation");
  B res;
  for(int j=0;j<8;j++)for(int i=0;i<rows;i++)res=res+magb(C.val(j,i));
  return upper(res)+B(allowance);
 }
};
void verify(Path&p,int id,B radius){
 V box=p.at(wide(0,1));
 B a=wide(p.a,p.d);
 State s(box,a);
 need(magb(a)<rat(1,2)&&s.z>0&&s.z<1&&sum(s.F)<rat(29,10)&&sum(s.u)+sum(s.v)<500,"Lipschitz box");
 // Positivity and a simple polar zero. w=(r/0.98)^2
 B hh=wide(s.v[1],radius)/t;
 B force=(48+32*a*wide(s.v[0],radius)-3*s.z)*wide(s.v[0],radius)+12*hh-2*a*sq(hh);
 cout<<"FORCE "<<id<<" "<<force.out(10)<<" "<<sum(s.F).out(5)<<" "<<(sum(s.u)+sum(s.v)).out(5)<<endl;
 need(force>0,"electric charge");
 B ext=radius+B(allowance);
 for(int k=0;k<54;k++){
  B w=hull(rat(k,64),rat(k+1,64)),dw=0,fv=0;
  for(int j=M;j>=1;j--){dw=dw*w+j*s.H[j];fv=fv*w+s.F[j];}
  need(dw+ext<0&&1+w*fv>ext,"pole monotonicity "+to_string(k)+" "+dw.out(10));
 }
 B pole=0;for(int j=M;j>=0;j--)pole=pole*rat(54,64)+s.H[j];
 need(pole+ext<0&&s.H[0]>ext,"pole bracket");
 auto [highDef,P]=high(s);
 Matrix A(D,D),B0(D,D),J(rows,D),C(rows,D);
 eval(p.p,p.a,&A,M);
 need(arb_mat_approx_inv(B0.x,A.x,bits),"inverse");
 eval(box,a,&J);
 arb_mat_mul(C.x,J.x,B0.x,bits);
 B err=highDef,R=P;
 int worst=-1;
 for(int j=0;j<D;j++){
  if(j>N&&j<=M)continue;
  if(j>=M+N)continue;
  B e,n;
  for(int i=0;i<D;i++)n=n+magb(B0.val(i,j));
  for(int i=0;i<rows;i++)e=e+magb(C.val(i,j)-(i==j?1:0));
  if(upper(e)>err)worst=j;
  err=maxb(err,e);R=maxb(R,n);
 }
 err=err+R*B(allowance);
 B res=p.residual();
 B test=err+R*(res/radius+3*radius);
 cout<<"ARC "<<id<<" "<<p.a.out(7)<<" "<<p.d.out(4)<<" "<<sqrt(wide(s.z,radius)).out(8)<<" "<<wide(s.H[0],radius).out(7)<<" "<<highDef.out(4)<<" "<<worst<<" "<<err.out(4)<<" "<<R.out(4)<<" "<<res.out(4)<<" "<<test.out(5)<<endl;
 need(test<1,"contraction");
}
