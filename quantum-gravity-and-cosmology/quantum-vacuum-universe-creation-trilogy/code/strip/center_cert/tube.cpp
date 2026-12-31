// Double-null characteristic validator, spherical strip
#include <flint/arb.h>
#include <flint/flint.h>
#include <cstdio>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <cassert>
#include <cfenv>
#include <limits>
using namespace std;
constexpr int p=10,n=(p+1)*(p+2)*(p+3)/6;
constexpr double ell2=0x1p-22, Delta=0x1p-9, infl=1.00000000001;
int prec=256;
int base[p+3],ix[p+1][p+1][p+1],xx[n],yy[n],bb[n];
unsigned short ii[n][(p+1)*(p+1)*(p+1)],jj[n][(p+1)*(p+1)*(p+1)];
int cnt[n];
void init(){
 int k=0;
 for(int g=0;g<=p;g++){
  base[g]=k;
  for(int b=0;b<=g;b++)for(int x=0;x<=g-b;x++){
   const int y=g-b-x; ix[x][y][b]=k;xx[k]=x;yy[k]=y;bb[k]=b;k++;
  }
 }
 base[p+1]=k;assert(k==n);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  int x=xx[i]+xx[j],y=yy[i]+yy[j],b=bb[i]+bb[j];
  if(x+y+b>p)continue;
  int r=ix[x][y][b]; int a=cnt[r]++; ii[r][a]=i;jj[r][a]=j;
 }
}
struct P{
 double c[n]{},e=0,mag=0,lo=0,a[p+1]{},tail=0;
 P(double x=0,double err=0){ c[0]=x;e=err;mag=fabs(x);a[0]=mag;lo=x;}
 void norm(){
  for(int g=0;g<=p;g++){
   double t=0;for(int i=base[g];i<base[g+1];i++)t+=fabs(c[i]); a[g]=t+1e-280;
  }
  double s=0;for(int g=1;g<=p;g++)s+=a[g];
  mag=(s+a[0])*infl;assert(mag<1e12);lo=c[0]-s-2e-12*mag;
 }
};
void prod(int g,P &r,const P&f,const P&h){
 for(int i=base[g];i<base[g+1];i++){
  double s=0;
  const int m=cnt[i];
  for(int j=0;j<m;j++)s+=f.c[ii[i][j]]*h.c[jj[i][j]];
  r.c[i]=s;
 }
}
void quot(int g,P&r,const P&f,const P&h,bool sq=false){
 for(int i=base[g];i<base[g+1];i++){
  double s=0; const int m=cnt[i]-1;
  for(int j=int(sq);j<m;j++)s+=r.c[ii[i][j]]*h.c[jj[i][j]];
  r.c[i]=(f.c[i]-s)/(h.c[0]*(sq?2:1));
 }
}
void prepare(P&r,const P&f,const P&h){
 r.norm(); double t=0;
 for(int i=1;i<=p;i++)for(int j=p+1-i;j<=p;j++)t+=f.a[i]*h.a[j];
 r.tail=infl*t+3e-13*(f.mag*h.mag+r.mag)+1e-250;
}
void emul(P&r,const P&f,const P&h){
 r.e=infl*(r.tail+f.e*h.mag+(f.mag+f.e)*h.e);
}
void equot(P&r,const P&f,const P&h){
 double low=h.lo-h.e-2e-12*(h.mag+h.e);
 r.e=low>0 ? infl*(r.tail+f.e+r.mag*h.e)/low : 1e99;
}
void prediv(P&r,const P&f,const P&h){
 r.norm();prepare(r,r,h);r.tail+=3e-13*f.mag;
}
P operator*(const P&f,const P&h){
 P r;for(int g=0;g<=p;g++)prod(g,r,f,h);
 prepare(r,f,h);emul(r,f,h); return r;
}
P operator/(const P&f,const P&h){
 assert(h.lo-h.e>1e-9);
 P r;for(int g=0;g<=p;g++)quot(g,r,f,h);
 prediv(r,f,h);equot(r,f,h);return r;
}
P root(const P&f){
 P r(sqrt(f.c[0]));for(int g=1;g<=p;g++)quot(g,r,f,r,true);
 prepare(r,r,r);r.e=infl*(r.tail+f.e+3e-13*f.mag)/r.lo;assert(r.lo>1e-9&&f.lo-f.e>1e-9);return r;
}
P operator+(const P&f,const P&h){
 P r;for(int i=0;i<n;i++)r.c[i]=f.c[i]+h.c[i];
 r.e=infl*(f.e+h.e+5e-16*(h.mag+f.mag)+1e-250);r.norm();return r;
}
P operator-(const P&f,const P&h){P r=h;for(double &d:r.c)d=-d; return f+r;}
P lin(double c,double x,double y,double b) {
 P r(c);r.c[ix[1][0][0]]=x;r.c[ix[0][1][0]]=y;r.c[ix[0][0][1]]=b;
 r.norm();r.e=5e-15*r.mag;return r;
}
P edge(const P&r,bool y1,bool zero=false){
 P f;
 for(int i=0;i<n;i++)if(!zero||!xx[i]){
  int j=y1?ix[xx[i]][0][bb[i]]:ix[0][yy[i]][bb[i]];
  f.c[j]+=r.c[i];
 }
 f.e=infl*(r.e+5e-15*r.mag+1e-250);f.norm();return f;
}
// The diagonal triangle has x increasing toward smaller u. Its top
// edge becomes the bottom of an ordinary rectangle, with x replaced
// by 1-x. Bivariate edge input has no powers of y.
P reverse_edge(const P&r){
 P f;
 for(int i=0;i<n;i++)if(!yy[i]){
  int h=1;
  for(int j=0;j<=xx[i];j++){
   f.c[ix[j][0][bb[i]]]+=(j%2?-h:h)*r.c[i];
   h=h*(xx[i]-j)/(j+1);
  }
 }
 f.norm();
 f.e=infl*(r.e+5e-12*r.mag+1e-250);
 return f;
}
void integrate(int g,P&r,const P&f,double h,bool y,bool tri=false,int db=0){
 for(int i=base[g];i<base[g+1];i++){
  int u=xx[i]+int(!y),v=yy[i]+int(y),b=bb[i]+db;
  double val=h*f.c[i]/(y?v:u);
  r.c[ix[u][v][b]]+=val;
  if(tri)r.c[y?ix[u+v][0][b]:ix[0][u+v][b]]-=val;
 }
}
double integerr(const P&f,double h,double db=0){
 return infl*((fabs(h)+fabs(db))*(f.e+f.a[p]+1e-14*f.mag)+fabs(db)*f.a[p-1]+1e-250);
}
// Non-polynomial Cauchy profile, powers on [z0,z1].
struct Ball{
 arb_t x;
 Ball(double a=0){arb_init(x);arb_set_d(x,a);}
 Ball(const Ball&b){arb_init(x);arb_set(x,b.x);}
 Ball&operator=(const Ball&b){arb_set(x,b.x);return *this;}
 ~Ball(){arb_clear(x);}
 double mid()const{return arf_get_d(arb_midref(x),ARF_RND_NEAR);}
 double err()const{return mag_get_d(arb_radref(x))+fabs(mid())*3e-16+1e-250;}
 double absup()const{return (fabs(mid())+err())*infl;}
};
#define OP(sign,fun) Ball operator sign(const Ball&a,const Ball&b){Ball c; fun(c.x,a.x,b.x,prec);return c;}
OP(+,arb_add) OP(-,arb_sub) OP(*,arb_mul) OP(/,arb_div)
#undef OP
struct Shape{
 Ball c[p+2];
 Shape(double z,double h){
  assert(z>0&&z<1);
  for(int full=0;full<=1;full++){
   Ball a(z),b(h);
   if(full){Ball d(h/2);a=a+d;arb_add_error(a.x,d.x);}
   Ball t=a*(1-a),t1=b*(1-2*a),t2=-1*b*b;
   // (t^2)p' = t' p. Interval over full subinterval bounds Taylor remainder.
   Ball r[5]={t*t,2*t*t1,2*t*t2+t1*t1,2*t1*t2,t2*t2};
   Ball f=-1/t;
   arb_exp(c[full?p+1:0].x,f.x,prec);
   Ball d[p+2];d[0]=c[full?p+1:0];
   for(int i=0;i<=p;i++){
    Ball rhs=t1*d[i]; if(i)rhs=rhs+2*t2*d[i-1];
    for(int j=1;j<=4&&j<=i;j++)rhs=rhs-r[j]*d[i-j+1]*(i-j+1);
    d[i+1]=rhs/(r[0]*(i+1));
    if(!full||i==p)c[i+1]=d[i+1];
   }
  }
 }
};
struct Profile{double z,h;P T,der;};
vector<Profile> pr;
void profiles(){
 vector<pair<double,double>> seg;
 for(int i=0;i<2048;){
  int j=min(i,2048-i);int step=j<8?1:j<16?2:j<32?4:j<64?8:j<128?8:j<256?16:j<512?32:64;
  if(i>=1024)step=j>512?64:j>256?32:j>128?16:j>64?8:64;
  seg.emplace_back(i/2048.,step/2048.);i+=step;
 }
 Ball area,ex=Ball(-1024)/31;
 arb_exp(ex.x,ex.x,prec);assert(arb_is_positive((Ball(5e-15)-ex).x));
 for(auto [z,h]:seg){
  P a;
  if(z<1./32||z>=31./32){
   assert(z+h<=1./32||z>=31./32);
   a.e=6e-15;
  }else{
   Shape s(z,h);
   for(int i=0;i<=p;i++){
    a.c[ix[0][i][0]]=s.c[i].mid(); a.e+=s.c[i].err();
   }
   a.e+=s.c[p+1].absup();a.e*=infl;a.norm();
  }
  for(int i=0;i<=p;i++)area=area+Ball(a.c[ix[0][i][0]])*h/(i+1);
  Ball e(a.e*h);arb_add_error(area.x,e.x);
  pr.push_back({z,h,P(),a});
 }
 P T(1);P A(area.mid(),area.err());
 assert(A.lo>A.e);
 for(auto &d:pr){
  d.der=d.der/A;
  d.T=T;for(int g=0;g<p;g++)integrate(g,d.T,d.der,-d.h,true);
  d.T.e=infl*(T.e+integerr(d.der,d.h));d.T.norm();
  T=edge(d.T,true);
 }
 printf("order=%d prec=%d segments=%zu area %.15g +/- %.3g T(1)=%.3g +/- %.3g\n",p,prec,pr.size(),A.c[0],A.e,T.c[0],T.e);
}
struct U{P R,D,M,Q;};
struct V{P K,T,F;};
struct Init{
 P B,m;
 Init(const P&b):B(b),m(4*b*b*b){}
 void slice(U&u,V&v,int j){
  bool first=j<(int)pr.size();Profile &d=pr[j%pr.size()];
  P r=B+lin((d.z+int(!first))/40,0,d.h/40,0);
  P vel=first?P(0)-2*r*d.T:P();
  P pi=first?root(P(12-3*ell2))*d.T:P();
  P psi=first?P(Delta):Delta*d.T;
  P f=first?P():-40*Delta*d.der;
  P pot=first?P(3*ell2):P(0,3*ell2);
  P w=r*r*(pi*pi+pot+f*f), l=r*f*f, y=m;
  P rhs;
  for(int g=0;g<=p;g++){
   prod(g,rhs,y,l); for(int i=base[g];i<base[g+1];i++)rhs.c[i]=w.c[i]-rhs.c[i];
   if(g<p)integrate(g,y,rhs,d.h/40,true);
  }
  y.norm();y.e=0;
  P a=w-y*l;
  // y is the polynomial primitive of the computed rhs, allow multiply/subtract rounding.
  y.e=infl*(m.e+integerr(a,d.h/40)+1e-13*d.h*(w.mag+y.mag*l.mag))/(1-infl*d.h/40*(l.mag+l.e));
  assert(y.e>=0&&y.e<1);m=edge(y,true);
  P s=root(1+vel*vel-y/r);
  u={r,(s-vel)/(2*s),y,r*(pi/s-f)/2};
  v={1/(4*u.D*s*s),r*(pi/s+f)/2,psi};
 }
};
void hom(U&u,const P&B,double a0,double da){
 // f=chi/B. u=B*(1-2f). A = a^2, t=B-chi
 P x=B*lin(a0,-da,0,0), t=B-x;
 P a=1-4*t;
 // A'=-4 sqrt(1-ell^2(1-A^3)/4).
 P v=a+(ell2/2)*(t-(1-a*a*a*a)/16);v.e+=ell2*ell2;
 P z=root(v),d=root(4-ell2+ell2*v*v*v);
 u={z*x,z/2+x*d/(2*z),d*d*x*x*x/(z*v),root(P(12-3*ell2))*x/(2*z)};
}
// M/R=(x D/a^2)^2 hence M=x^3 D^2/a^3.
long long cells=0;
// Final comparison for each cell. f.mag, f.lo and f.tail enclose the
// polynomial quantities with explicit binary64 rounding allowances.
// The bootstrap errors on the seven components are Arb-verified vs
// BOTH the proposed box and the outgoing propagated error.
void strict(const Ball&b){if(!arb_is_positive(b.x)){fprintf(stderr,"failed strict Arb check %lld\n",cells);abort();}}
Ball product_error(const P&v,const P&a,const Ball&ae,const P&b,const Ball&be){
 return Ball(v.tail)+ae*b.mag+be*(Ball(a.mag)+ae);
}
Ball division_error(const P&v,const Ball&ae,const P&b,const Ball&be){
 Ball den=Ball(b.lo)-be;
 strict(den-1e-9);
 return (Ball(v.tail)+ae+be*v.mag)/den;
}
Ball int_error(const P&f,const Ball&e,double h,double db=0){
 // Grade sums are binary64 sums of at most 66 nonnegative terms.
 return (Ball(fabs(h))+fabs(db))*(e+Ball(f.a[p])*(1+2e-14)+7e-15*f.mag)
          +Ball(fabs(db))*f.a[p-1]*(1+2e-14)+1e-260;
}
void certify(const U&u,const V&v,const P&S,const P&J,const P&L,
             const P&H,const P&A,const P&W,const P&C,const P&E,const P&Z,
             const P&G,const P&O,const P&I,const P&N,const P&Pta,
             const double*e0,const double*ne,double dy,double dx,double db){
 auto &[r,d,m,q]=u;auto &[k,t,f]=v;
 Ball s=division_error(S,m.e,r,r.e);
 Ball j=product_error(J,S,s,k,k.e);
 Ball l=j+k.e+Ball(8e-16)*(Ball(k.mag)+J.mag)+1e-260;
 Ball a=division_error(A,product_error(H,d,d.e,J,j),r,r.e);
 Ball c=division_error(C,product_error(W,t,t.e,t,t.e),k,k.e);
 Ball z=division_error(Z,product_error(E,d,d.e,t,t.e),r,r.e);
 Ball g=division_error(G,q.e,r,r.e);
 Ball i=division_error(I,product_error(O,G,g,q,q.e),d,d.e);
 Ball nn=product_error(N,I,i,k,k.e);
 Ball pt=product_error(Pta,G,g,L,l);
 Ball rm=Ball(r.mag)+r.e,km=Ball(k.mag)+k.e,dm=Ball(d.mag)+d.e;
 Ball rd=rm*km*dm;
 Ball src=arb_is_positive((Ball(f.lo)-f.e-Delta/2).x)?Ball():rd*.003;
 Ball pot=3*ell2;
 Ball check[]={int_error(L,l,dy),int_error(A,a,dy)+pot*rd*dy,
  int_error(C,c,dy)+pot*rm*rm*(Ball(L.mag)+l)*dy,int_error(Z,z,dy)+src*dy,
  int_error(N,nn,dx,db),int_error(Pta,pt,dx,db)+src*(Ball(fabs(dx))+fabs(db)),
  int_error(G,g,dx,db)};
 const P* vars[]={&r,&d,&m,&q,&k,&t,&f};
 for(int h=0;h<7;h++){
  // Enclose rounding in coordinate widths h/40 and 2hB.
  Ball total=(check[h]+e0[h])*(1+1e-13);
  strict(Ball(ne[h])-total);
  strict(Ball(vars[h]->e)-total);
 }
}
bool debug=false;
bool step(U&u,V&v,double dy,double dx,double db,bool tri=false){
 ++cells;
 P S,L,J,H,A,W,C,E,Z,G,O,I,N,Pta;
 auto &[r,d,m,q]=u;auto &[k,t,f]=v;
 P* vars[]={&r,&d,&m,&q,&k,&t,&f};double e0[7];
 for(int i=0;i<7;i++)e0[i]=vars[i]->e;
 for(int g=0;g<=p;g++){
  quot(g,S,m,r);
  prod(g,J,S,k);
  for(int i=base[g];i<base[g+1];i++)L.c[i]=k.c[i]-J.c[i];
  prod(g,H,d,J);quot(g,A,H,r);
  prod(g,W,t,t);quot(g,C,W,k);
  prod(g,E,d,t);quot(g,Z,E,r);
  quot(g,G,q,r);
  prod(g,O,G,q);quot(g,I,O,d);
  prod(g,N,I,k);
  prod(g,Pta,G,L);
  if(g<p){
   integrate(g,r,L,dy,true,tri);integrate(g,d,A,dy,true,tri);integrate(g,m,C,dy,true,tri);integrate(g,q,Z,dy,true,tri);
   integrate(g,k,N,-dx,false,tri);integrate(g,t,Pta,-dx,false,tri);integrate(g,f,G,dx,false,tri);
   if(db&&g<p-1){
    integrate(g,k,N,-db,false,false,1);integrate(g,t,Pta,-db,false,false,1);integrate(g,f,G,db,false,false,1);
   }
  }
  if(g<p)continue;
  for(auto b:vars)b->norm();
  prediv(S,m,r);prepare(J,S,k);L.norm();prepare(H,d,J);prediv(A,H,r);
  prepare(W,t,t);prediv(C,W,k);prepare(E,d,t);prediv(Z,E,r);
  prediv(G,q,r);prepare(O,G,q);prediv(I,O,d);prepare(N,I,k);prepare(Pta,G,L);
  for(int j=0;j<7;j++){
   e0[j]=infl*(e0[j]+1e-14*vars[j]->mag+1e-250);
   vars[j]->e=e0[j]*1.01;
  }
  for(int it=0;it<32;it++){
   if(!(r.lo>r.e && d.lo>d.e && k.lo>k.e))break;
   equot(S,m,r);emul(J,S,k);L.e=infl*(k.e+J.e+1e-15*(k.mag+J.mag)+1e-250);
   emul(H,d,J);equot(A,H,r); emul(W,t,t);equot(C,W,k);emul(E,d,t);equot(Z,E,r);
   equot(G,q,r);emul(O,G,q);equot(I,O,d);emul(N,I,k);emul(Pta,G,L);
   const double rm=r.mag+r.e,km=k.mag+k.e,dm=d.mag+d.e;
   const double pot=infl*3*ell2;
   const double source=f.lo>f.e+Delta/2+1e-14 ? 0 : .0031*rm*km*dm;
   double ne[]={integerr(L,dy),integerr(A,dy)+dy*pot*rm*km*dm,integerr(C,dy)+dy*pot*rm*rm*(L.mag+L.e),integerr(Z,dy)+dy*source,
                integerr(N,dx,db),integerr(Pta,dx,db)+(fabs(dx)+fabs(db))*source,integerr(G,dx,db)};
   bool good=true;
   for(int j=0;j<7;j++){
    ne[j]=infl*(e0[j]+ne[j]);
    if(!(ne[j]<=vars[j]->e))good=false;
   }
   if(good){
    certify(u,v,S,J,L,H,A,W,C,E,Z,G,O,I,N,Pta,e0,ne,dy,dx,db);
    for(int j=0;j<7;j++)vars[j]->e=ne[j];
    u={edge(r,true),edge(d,true),edge(m,true),edge(q,true)};
    if(tri)u={reverse_edge(u.R),reverse_edge(u.D),reverse_edge(u.M),reverse_edge(u.Q)};
    v={edge(k,false,tri),edge(t,false,tri),edge(f,false,tri)};
    return true;
   }
   for(int j=0;j<7;j++)vars[j]->e=ne[j]*(it<5?1.005:1.04);
  }
  if(debug){printf("cell failure h %.4g %.4g\n",dy,dx);int j=0;for(auto b:vars){printf("  a %.4g +/-%.3g e0 %.3g e %.3g\n",b->c[0],b->mag-fabs(b->c[0]),e0[j++],b->e);}}
 }
 return false;
}
void y_to_x(P& f){for(int i=0;i<n;i++)if(yy[i]){int k=ix[yy[i]][xx[i]][bb[i]];swap(f.c[k],f.c[i]);}}
double floorc(P r){
 double f=r.lo-r.e;return f;
}
bool check(double b,double db,double cut,double stop){
 P B=lin(b,0,0,db);Init seed(B);
 vector<U> vs(pr.size()*2);vector<double> hs;
 vector<U> us;
 for(double x=1;x>cut;){
  double h=min(x-cut,ldexp(1.,ilogb(x)-4));
  hom(us.emplace_back(),B,x,h);
  hs.push_back(h);x-=h;
 }
 if(debug)printf("u cells = %zu\n",us.size());
 for(int i=0;i<(int)vs.size();i++){
  U& a=vs[i];V v;seed.slice(a,v,i);
  y_to_x(a.R);y_to_x(a.M);y_to_x(a.Q);y_to_x(a.D);
  Profile &s=pr[i%pr.size()];double dy=s.h/40;
  double y=(s.z+int(i>=(int)pr.size())+s.h)/40;
  for(int j=i;j>=0;j--){
   double h=pr[j%pr.size()].h/40;
   if(!step(vs[j],v,dy,j==i?-h:h,0,j==i)){
    printf("fail tri y=%.8g i=%d j=%d\n",y,i,j);return false;
   }
  }
  for(int j=0;j<(int)us.size();j++){
   double h=2*hs[j];
   if(!step(us[j],v,dy,h*b,h*db)){
    printf("fail core y=%.8g i=%d j=%d\n",y,i,j);return false;
   }
   U&u=us[j];
   P c=edge(u.M,false)-edge(u.R,false);
   if(floorc(c)>0){
    Ball m(c.c[0]);
    for(int q=1;q<n;q++)m=m-fabs(c.c[q]);
    m=m-c.e;
    strict(m-Ball(1)/10000000);
    double f=1;for(int a=0;a<=j;a++)f-=hs[a];
    printf("PASS %.12g +/- %.12g f=%.17g y=%.17g j=%d margin>%.6g cells=%lld\n",b,db,f,y,j,m.mid()*.99999,cells);fflush(stdout);
    return true;
   }
  }
  if(debug&&(i%8==0||y>=stop)){
   U&u=us.back();P r=edge(u.R,false),m=edge(u.M,false),q=edge(u.Q,false);
   printf("i=%d y=%.7g r=%.5g+/-%.2g m=%.6g+/-%.2g Q=%.3g+/-%.2g F=%.3g+/-%.2g c=%.6g\n",i,y,r.c[0],r.e,m.c[0],m.e,q.c[0],q.e,v.F.c[0],v.F.e,m.c[0]/r.c[0]);fflush(stdout);
  }
  if(y>=stop)break;
 }
 return false;
}

int main(){
 static_assert(numeric_limits<double>::is_iec559&&numeric_limits<double>::digits==53);
 assert(fegetround()==FE_TONEAREST);
 flint_set_num_threads(1);init();
 struct Slice{ double center,half,cut; };
 const Slice grid[]={
  {.2005,.00050001,0x1p-11}, {.202,.00100001,0x1p-10},
  {.204,.00100001,0x1p-8}, {.206,.00100001,0x1p-8},
  {.209,.00200001,0x1p-8}, {.213,.00200001,0x1p-7},
  {.217,.00200001,.02}, {.221,.00200001,.02},
  {.225,.00200001,.02}, {.229,.00200001,.02},
  {.233,.00200001,.02}, {.237,.00200001,.02},
  {.241,.00200001,.02}, {.2465,.00350001,0x1p-4}
 };
 for(int precision:{256,512}){
  prec=precision;pr.clear();cells=0;
  feclearexcept(FE_ALL_EXCEPT);
  profiles();
  Ball last=Ball(1)/5;
  for(auto a:grid){
   Ball left=Ball(a.center)-a.half,right=Ball(a.center)+a.half;
   strict(last-left); strict(right-last);
   strict(Ball(1)/4-right*(1-a.cut));
   if(!check(a.center,a.half,a.cut,.05))return 1;
   last=right;
  }
  // J <= 1/(2 sqrt(4-ell^2)).
  strict(last*last*4*(4-ell2)-1);
  assert(!fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
  printf("COVER bits=%d pieces=%zu cells=%lld margin>1e-7\n",prec,sizeof(grid)/sizeof(grid[0]),cells);
 }
 flint_cleanup();
}
