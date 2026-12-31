#include "ray.hpp"
#include "tight.inc"
#include "axisellipse.inc"
#include "safe.h"
using Mat=vector<BS>;
B link(int j,int m){return sqrt(B(j*j-4)*(j*j-m*m)/(B(j*j)*(4*j*j-1)));}
BS basis(int m,int N,B x){
 int l=max(2,m);
 B fac=B(2*l+1)/2;
 for(int i=1;i<=l-2;i++)fac=fac*(l+2+i)/i;
 BS v(N);v[0]=sqrt(fac*powi((1-x)/2,m+2)*powi((1+x)/2,abs(m-2)));
 B last;
 for(int i=1;i<N;i++,l++){
  B next=link(l+1,m);v[i]=((x+B(2*m)/(l*(l+1)))*v[i-1]-(i>1?last*v[i-2]:B()))/next;last=next;
 }
 return v;
}
constexpr int LAT=256;
int start(int m){return m<=28?0:m<=56?145:190;};
struct Basis{
 Mat p,q;
 Basis(int m,int n){
  for(int j=start(m);j<=LAT;j++){
   B x=costurn(B(j)/(2*LAT));
   p.push_back(basis(m,n,x));q.push_back(basis(m,n,-x));
  }
 }
};
B lowerSquare(B a,B b,B cor){
 return sqr(large(0,large(small(lower(a),lower(b)),small(-upper(a),-upper(b)))-cor));
}
BS precise(Fit &f,B c){
 B y=(c-f.c0)/f.rc,x=center(y);
 require(bound(x)<1);
 BS u;
 for(auto&v:f.V){
  B d0,d1,dd;
  for(int i=int(v.size())-1;i>=1;i--){
   B r=i*v[i]+2*x*d0-d1;d1=d0;d0=r;
   dd=dd+bound(v[i])*i*i*(i*i-1)/3;
  }
  u.push_back(inflate(val(v,x),radius(y)*(bound(d0)+radius(y)*dd/2)));
 }
 return u;
}
void angle(Fit&f,BS&nodes,B c,B pos){
 if(!(pos>0))return;
 thread_local map<pair<int,int>,Basis> cache; if(cache.size()>1)cache.clear();
 auto&b=cache.try_emplace(make_pair(f.m,f.N),f.m,f.N).first->second;
 BS u=precise(f,c);
 B s;
 for(int i=0;i<f.N;i++){
  int j=f.m+i;
  B t=sqrt(B(2*j+1)/2)*bound(u[i]);
  B z=j*(j+1)-f.m*f.m;
  B y=sqr(z)/4+((z-f.m)*(z-3*f.m-2)+(z+f.m)*(z+3*f.m-2))/16;
  s=s+sqrt(y)*t;
 }
 B cor=s*sqr(PI()/(2*LAT))/8+f.eps;
 B ap,aq;
 for(int j=0;j<=LAT-start(f.m);j++){
  B p,q;
  for(int i=0;i<f.N;i++){
   arb_addmul(p.x,u[i].x,b.p[j][i].x,bits);arb_addmul(q.x,u[i].x,b.q[j][i].x,bits);
  }
  if(j)nodes[j-1]=nodes[j-1]+pos*(lowerSquare(p,ap,cor)+lowerSquare(q,aq,cor));
  ap=p;aq=q;
 }
}
B heat(B t){
 if(has0(t))return 1/(2*PI());
 return t/expm1(2*PI()*t);
}
// t = mid + radius cos(phi). Taylor bound in phi on each closed panel.
BS minima(Mat &p,int N,B error,B centerZ,B radZ){
 BS out(N,-error);
 int K=N>=256?8:5;
 Grid g(N);
 for(int i=0;i<int(p.size());i++){
  BS v=p[i];while(v.size()>1&&bound(v.back())<decimal("1e-14")){
   error=bound(v.back());v.pop_back();for(B&x:out)x=x-error;
  }
  if(i&&l1(v)<decimal("1e-9")){
   B e=l1(v);for(B&x:out)x=x-e;continue;
  }
  BS value(N);
  for(int s=0;s<=K;s++){
   if(s==K){
    B rem=l1(v);for(auto&x:value)x=x-rem;break;
   }
   for(int j=0;j<N;j++){
    B a;
    for(int h=0;h<int(v.size());h++)arb_addmul(a.x,v[h].x,g.co[((2*j+1)*h+s*N)%(4*N)].x,bits);
    if(!s){
     if(!i)value[j]=a;
     else if(i==1)value[j]=lower(a*centerZ-radZ*bound(a));
     else if(i==2)value[j]=lower(a*(2*sqr(hull(centerZ-radZ,centerZ+radZ))-1));else value[j]=-bound(a);
    }else value[j]=value[j]-bound(a);
   }
   for(int h=0;h<int(v.size());h++)v[h]=v[h]*h*PI()/(2*N*(s+1));
  }
  for(int j=0;j<N;j++)out[j]=out[j]+value[j];
 }
 return out;
}
void solve(Row r,ostream &out){
 int m=r[0],l=r[1],N=r[5],panels=r[7];
 Param z(B(r[8])/1000000,B(r[9])/1000000),t(B(r[2])/100,B(r[3])/100);

 Fit f(m,l,z.lo,z.hi,t.lo,t.hi,r[4]);
 int cap=m<26?60:m<64?36:32;
 while(int(f.E.size())>cap){f.res=f.res+bound(f.E.back());f.E.pop_back();}
 require(f.res<B(1)/2);
 B prec=decimal("3e-7");
 B charge;
 for(int g:{16,32,48}){
  B M=-10000;
  for(int i=0;i<g/4;i++)for(int j=0;j<g;j++)
   M=large(M,logM(f,z.pt(i,g/4,0),z.pt(i+1,g/4,0),t.pt(j,g,0),t.pt(j+1,g,0),N,true));
  charge=upper(2*exp(M)*f.res);
  if(charge<prec)break;
 }
 out<<f.res.str(6)<<" "<<charge.str(6)<<" ";
 require(charge<decimal("2e-4"));
 int n=order(f,z,t,true,B(r[10])/10,prec/2,N);
 out<<n<<" ";
 int k=order(f,z,t,false,B(r[6])/10,prec/(4*n),N);
 k+=k%2;out<<k<<" ";
 require(r.size()==11);require(n>=1&&k>=2&&k<1000&&n<600);
 Grid X(n),Y(k);Mat temp(k,BS(n)),model(n,BS(k));
 for(int i=0;i<n;i++){
  B Z=z.c+z.r*X.node(i);Kerr b(Z);BS values(k);
  for(int j=0;j<k;j++){
   B T=t.c+t.r*Y.node(j),w=freq(Z,T,m)/2;
   values[j]=rescaled(b,m,w,T,f.approx(b.a*w));
  }
  BS tr=Y.trans(values);
  for(int j=0;j<k;j++)temp[j][i]=tr[j];
 }
 B err=charge+prec;
 for(int j=0;j<k;j++){
  BS v=X.trans(temp[j]);
  for(int i=0;i<n;i++){
   model[i][j]=center(v[i]);err=err+radius(v[i]);
  }
 }
 out<<upper(err).str(7)<<" ";require(err<decimal("0.001"));
 while(model.size()>1&&l1(model.back())<decimal("1e-10")){
  err=err+l1(model.back());model.pop_back();
 }
 // Ten closed spin slices of the same model.
 for(int p=0;p<10;p++){
 B Z=hull(z.lo+2*z.r*p/10,z.lo+2*z.r*(p+1)/10),fac=(1+sqr(Z))/(16*sqr(PI()));
 Kerr cell(Z);
 BS low=minima(model,panels,err,B(2*p-9)/10,B(1)/10),nodes(LAT+1);
 bool use=(m==l && m<=100)||(m>=2 && m<=18 && l==m+1);
 B cost,top=t.hi,mass,edge=t.hi;
 for(int j=0;j<panels;j++){
  B bottom=t.c+t.r*costurn(B(j+1)/panels);
  B v=hull(bottom,top),X=PI()*Z*(2*m+Z*v),dz=top-bottom;require(dz>0);
  top=bottom;
  if(upper(X)<0)continue;
  B A=lower(low[j]+exp(-2*X)+exp(-4*PI()*freq(Z,v,m)));
  B W=lower(X),p=upper(X);
  B G=ceilingG(l,m,large(0,upper(chrom(Z,v,m))));
  if(A<0){
   if(m>2){
    B c=large(0,upper(chrom(Z,v,m))),e=l*(l+1)+4,U=(m-2)*(m-2);
    B D=e-U+4*c+sqr(large(0,sqr(c)-U))/(4*U);
    if(c<m)D=small(D,e-m*m+4*(m+c)/(m-c));
    if(D>0)G=small(G,2*sqrt(D*(e+sqr(c)+4*c))/(m-2));
   }
   B h=large(large(0,lower(v)),-upper(v));
   B pay=heat(h);
   if(W>0)pay=small(pay,-A*heat(lower(v))/(-expm1(-2*W)));
   B debit=upper(fac*dz*G*pay);
   if(m<=7) {
    B left=large(0,lower(v)),right=upper(v);
    if(right>left) {
     B piece=panel(cell,l,m,left,right,1,false)*(right-left);
     if(lower(v)<0&&m>0)piece=piece+panel(cell,l,m,0,-lower(v),-1,false)*(-lower(v));
     debit=small(debit,piece);
    }else if(m>0&&right<0)
     debit=small(debit,panel(cell,l,m,-right,-lower(v),-1,false)*(right-lower(v)));
   }
   cost=cost+upper(debit);
  }else if(use&&W>0){
   B Y=bound(v),u=tanh(W/2);
   B b=A*heat(upper(v))/(-expm1(-2*p))*u-(1-u)*Y*coth(PI()*Y)/2;
   if(b>0)mass=mass+lower(b*dz*fac);
  }
  if(use&&(j%3==2||j+1==panels)){angle(f,nodes,chrom(Z,hull(bottom,edge),m),mass);edge=bottom;mass=B();}
 }
 if(m>0&&m<=9&&r[2]<0)cost=cost+piece(cell,l,m,B(-r[2])/100,B(38*m)/100,-1,24);
 out<<" "<<upper(cost).str(11);
 if(use)for(int j=0;j<LAT-start(m);j++)out<<" "<<lower(nodes[j]).str(10);
 }
}
int main(int,char**v){return parallel(v,v[3],solve);}
