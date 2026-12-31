// Alternate enclosure engine. Only the generic FLINT value wrappers are shared.
#include "balls.hpp"
#include <thread>
#include <mutex>
#include <atomic>
#include <map>
#include <tuple>
using V=vector<B>;
B dec(const string& s){return decimal(s.c_str());}
B zero;
B err(B x,B y){return inflate(x,upper(y));}
B pos(C z){auto x=floorMag(z);if(!(x>0))cerr<<"DIV "<<z.real().str()<<" "<<z.imag().str()<<endl;require(x>0);return x;}
B fr(int p,int q){return B(p)/q;}
C ii(B x){return C(0,x);}
struct Spin{
 B a,d,b,k,o,f; bool near;
 Spin(string spin):a(dec(spin)),d(sqrt(1-a*a)),b(1-d),k(d/(2*b)),o(a/(2*b)),
 f(b/(2*sqr(PI()*d))),near(a>decimal(".94")){}
};
struct Angular{B E,g;};
Angular sph(int l,int m,B c){
 // Sturm elimination with a separate Rayleigh residual. Keep two ghost rows.
 int index=l-2,n=l+48;
 vector<array<B,3>> mat(n+2);
 V X(n+4),T(n+4);
 for(int j=2;j<n+5;j++){
   X[j-2]=fr(-2*m,j*(j+1));
   T[j-2]=(j*j-4)/(j*sqrt(B(4*j*j-1)));
 }
 for(int i=0;i<n;i++){
   mat[i]={B((i+2)*(i+3))+4*c*X[i]-sqr(c)*(sqr(T[i])+sqr(X[i])+sqr(T[i+1])),
     c*T[i+1]*(4-c*(X[i]+X[i+1])),-sqr(c)*T[i+1]*T[i+2]};
 }
 auto h=mat;
 auto count=[&](B t,B cost){
   h=mat;
   int count=0;
   for(int i=0;i<n;i++){
     B e=h[i][0]-t-(i+2>=n?cost:zero);
     require(e>0||e<0);
     if(e<0)count++;
     h[i][0]=e;
     for(int j=1;j<=2;j++){
       B u=h[i][j]/e;
       for(int r=j;r<=2;r++) h[i+j][r-j]=h[i+j][r-j]-h[i][r]*u;
       h[i][j]=u;
     }
   }
   return count;
 };
 // Root finding only provides a seed.
 double L=-100,R=l*(l+1)+100;
 vector<array<double,3>> tri(n+2);
 for(int i=0;i<n;i++)for(int j=0;j<3;j++)tri[i][j]=mat[i][j].guess();
 for(int q=0;q<45;q++){
   auto D=tri; int neg=0;double x=(L+R)/2;
   for(int i=0;i<n;i++){
     double p=D[i][0]-x;neg+=p<0;
     if(!p)p=1.e-70;
     for(int j=1;j<3;j++)for(int r=j;r<3;r++)D[i+j][r-j]-=D[i][r]*D[i][j]/p;
   }
   if(neg<=index)L=x;else R=x;
 }
 B shift;arb_set_d(shift.x,L-2e-8);count(shift,0);
 V v(n+2);v[index]=1;
 for(int k=0;k<6;k++){
   for(int i=0;i<n;i++)for(int j=1;j<=2&&i+j<n;j++)v[i+j]=v[i+j]-v[i]*h[i][j];
   B ss;
   for(int i=n-1;i>=0;i--){
     v[i]=center(v[i]/h[i][0]-h[i][1]*v[i+1]-h[i][2]*v[i+2]);
     ss=ss+sqr(v[i]);
   }
   B norm=sqrt(ss);require(norm>0);
   for(auto& u:v)u=k==5?u/norm:center(u/norm);
 }
 // Reconstruct H v using two applications of the multiplication operator.
 auto xmul=[&](V y){
   V out(n+2);
   for(int i=0;i<n+2;i++)out[i]=X[i]*y[i]+(i?T[i]*y[i-1]:zero)+(i<n+1?T[i+1]*y[i+1]:zero);
   return out;
 };
 V u=xmul(v),z=xmul(u); B e,p,rr;
 for(int i=0;i<n+2;i++){
   z[i]=(i+2)*(i+3)*v[i]+c*(4*u[i]-c*z[i]);
   e=e+v[i]*z[i];
   p=p+sqrt(B(2*i+5)/2)*v[i]*(m==2&&i%2?-1:1);
 }
 e=center(e);
 for(int i=0;i<n+2;i++)rr=rr+sqr(bound(z[i]-e*v[i]));
 B rad=upper(sqrt(rr)),gap=fr(7*l,10),w=4*c+sqr(c);
 B den=(n+2)*(n+3)-w-e-gap;
 require(rad<decimal("1e-32")&&den>0);
 require(count(e-gap,0)==index && count(e+gap,sqr(w)/den)==index+1);
 return {err(e,rad),sqr(err(p,2*rad*(1+(1+w+bound(e))/gap)))};
}
// h and t dh/dt. The conjugate prefactor at either end uses just the larger root.
struct Ode{
 C L,A,B0,C0;
 Ode(const Spin& s,int m,C w,C Q,int side){
    B d=side*s.d;
    C z=2*(1+d)*w;
    L=ii(2*d)*w;A=6-ii(2)*z;B0= -3*L-2*w*(z-m*s.a);C0=6-Q-ii(5)*z;
 }
 pair<C,C> initial(C t,C ratio,C bias,int N,bool maj){
   // ratio=t/L, bias=2-iK/(side*d), so the recurrence is regular also at w=0.
   C u(0),v(1),y(1),dy(0);
   B q=fr(4,5),r=bound(ratio),c=bound(C0),a=bound(A),b=bound(bias),x=bound(t);
   for(int n=1;;n++){
     C m=C0+(n-1)*(A+n-2),p=t*(2*n+6),D=n*(n+bias);
     C next=maj?C(upper(r*(bound(m)*bound(v)+bound(p)*bound(u))/pos(D))):ratio*(m*v+p*u)/D;
     u=v;v=next;y=y+v;dy=dy+n*v;
     B j=n+1;
     if(n>=N&&j>b&&r*(1+a/j+c/sqr(j)+x*(2/j+6/sqr(j))/q)<q*(1-b/j)){
       B rem=large(bound(v),q*bound(u));
       return {inflate(y,4*rem),inflate(dy,(4*n+20)*rem)};
     }
     require(n<700);
   }
 }
 // Analytic bound via a logarithmic norm on [t0,40], followed by damping.
 B maximum(B w,B rad,const Spin&s,int l,C bias){
   B low=2*s.d*(w-rad),t=low/6,scale=l+4;
   auto uv=initial(C(t),C(fr(1,6)),bias,36,true);
   B factor=bound(uv.first)+bound(uv.second)/scale,growth;
   while(t<40){
     B x=small(40,fr(3,2)*t);
     B sep=sqrt(sqr(low)+sqr(large(0,t-2*s.d*rad)));
     B m=upper(-5+4*rad-2*t+bound(B0+L*(A+2*L))/sep);
     B p=scale+x*(10*x+bound(C0))/(sep*scale);
     growth=growth+log(x/t)*(m+sqrt(sqr(m)+sqr(p)))/2;
     t=x;
   }
   B drift=2-(bound(A-10+2*L)+bound(B0+10*L)/t)/(t-bound(L));
   B beta=(bound(C0-5*A+30)+bound(-5*B0-30*L)/t)/(1-bound(L)/t);
   require(drift>1);
   return upper(factor*exp(growth+beta/t)*powi(t,5)*(1+(scale+5)/t));
 }
 C amplitude(C bias,int T){
   B t=L.imag()/3;
   auto uv=initial(C(t),ii(fr(-1,3)),bias,130,false);
   C f=uv.first,g=uv.second/t;
   while(t<T){
     B e=small(T-t,t*fr(23,100));
     C den=t*(t-L),a=2*t*t+A*t+B0,b=2*t-L,c=10*t+C0,d=A+4*t;
     C aa=-a*e/den,bb=-b*e/den,cc=-c*sqr(e)/den,dd=-d*sqr(e)/den,ee=-sqr(e)/den,j=ee*e;
     C f0=f,g0=g,col[2],dcol[2];
     for(int k=0;k<2;k++){
     C u(0),v(1-k),z(k);
     f=v+z;g=z;
     for(int n=0;;n++){
       C term=((n+1)*(aa+n*bb)*z+(cc+n*dd+n*(n-1)*ee)*v+(2*n+8)*j*u)/((n+1)*(n+2));
       u=v;v=z;z=term;
       f=f+z;g=g+(n+2)*z;
       int N=n+2;
       if(N>=100+int(2*t.guess())&&N%8==0){
         B q=fr(9,10),w=N-1;
         if(bound(bb)+bound(aa)/w+(bound(ee)+bound(dd)/w+bound(cc)/sqr(w))/q+bound(j)*(2/w+8/sqr(w))/sqr(q)<q){
           B rem=large(bound(z),large(q*bound(v),sqr(q)*bound(u)));
           f=inflate(f,9*rem);g=inflate(g,9*(N+10)*rem)/e;break;
         }
       }
       require(n<450);
     }
     col[k]=f;dcol[k]=g;
     }
     f=f0*col[0]+e*g0*col[1];g=f0*dcol[0]+e*g0*dcol[1];
     t=t+e;
   }
   C F=powi(t,5)*f,G=powi(t,4)*(5*f+t*g);
   C m=A-10,n=B0+10*L,p=C0-5*A+30,r=-5*B0-30*L;
   B alpha=2-(bound(m+2*L)+bound(n)/t)/(t-bound(L));
   B beta=(bound(p)+bound(r)/t)/(1-bound(L)/t);
   require(alpha>1);
   B U=(bound(F)+bound(G)/alpha)*exp(beta/(alpha*t)),V=(bound(G)+U*beta/t)/alpha;
   // Form an unscaled finite adjoint polynomial, explicitly collect both defect polynomials.
   int N=2*T;
   vector<C> x(N+1),y(N+1),rf(N+4),rg(N+4);
   x[0]=C(1);y[0]=C(fr(1,2));
   for(int i=0;i<=N;i++){
      if(i){
        x[i]=-rf[i+1]/(-i);
        y[i]=(x[i]+rg[i])/2;
      }
      rf[i+1]=rf[i+1]-i*x[i];rf[i+2]=rf[i+2]-p*y[i];rf[i+3]=rf[i+3]-r*y[i];
      rg[i]=rg[i]+x[i]-2*y[i];rg[i+1]=rg[i+1]-(i+m)*y[i];rg[i+2]=rg[i+2]+((i+1)*L-n)*y[i];
   }
   C X,Y;B loss;
   for(int i=N;i>=0;i--){X=X/t+x[i];Y=Y/t+y[i];}
   for(int i=0;i<=N+3;i++){
     loss=loss+V*bound(rg[i])/powi(t,i);
     if(i>=2)loss=loss+U*bound(rf[i])/((i-1)*powi(t,i-1));
   }
   return inflate(X*F+Y*(1-L/t)*G,loss);
 }
};
struct Row{
 Spin s;
 int l,m;
 // The determinant uses two conjugate jets. Stripped phases have unit joint modulus.
 pair<B,B> data(B w,B rad,C eign,B g,int kind,bool maj=false,int T=30){
   B d=s.d;
   C z=maj?inflate(C(w),rad):C(w),K=2*(1+d)*z-m*s.a,H=2*s.b*z-m*s.a;
   C c=s.a*z,Q=eign+c*c-2*m*c,h=ii(d)*z;
   C ap=2-ii(1)*K/d,am=2+ii(1)*H/d,der=ap-am+h;
   Ode out(s,m,z,Q,1),in(s,m,z,Q,-1);
   auto v=out.initial(h,C(fr(1,2)),ap,maj?42:168,maj);
   auto u=in.initial(-h,C(fr(1,2)),am,maj?42:168,maj);
   // Both jets require mu-nu+t. At the inner end mu=am, nu=ap.
   C det=v.first*u.second+u.first*v.second;
   B W=maj?powi(d,8)/256*sqr(bound(v.first)*bound(u.second)+bound(u.first)*bound(v.second)):powi(d,8)/256*norm(det);
   C mc=m*c-c*c;
   C ts=(Q*Q+4*mc)*(sqr(Q-2)+36*mc)+48*(2*Q-1)*(c*c-mc)+144*sqr(z*d);
   auto fac=[&](C p){
     return pos(p+ii(d))*pos(p-ii(d))*pos(p+ii(2*d))*pos(p-ii(2*d));};
   B Aterm,Bterm,heat;
   if(maj){
     Aterm=W*sqr(d)*bound(ts)/(8*s.b*fac(H));
     B p=bound(H)/(2*s.b);
     heat=(s.k/PI()+p+PI()*sqr(p)/(3*s.k*(1-sqr(rad/s.k))))/2;
     if(kind==0){
       B Z=bound(K);
       B top=g*powi(w+rad,5)*(Aterm+heat*Z*(sqr(Z)+sqr(d))*(sqr(Z)+4*sqr(d)));
       return {upper(top),out.maximum(w,rad,s,l,ap)};
     }
     return {upper(g*(Aterm/(fac(K)*pos(K))+heat+p)),zero};
   }
   B p=w-m*s.o,q=K.real();
   require(ts.real()>0);
   Aterm=W*sqr(d)*ts.real()/(8*s.b*(sqr(H.real())+sqr(d))*(sqr(H.real())+4*sqr(d)));
   B f=(sqr(q)+sqr(d))*(sqr(q)+4*sqr(d));
   heat=has0(p)?err(s.k/(2*PI()),bound(p)):p/expm1(2*PI()*p/s.k);
   if(kind==0){
     B numerator=g*powi(w,5)*(Aterm-heat*q*f);
     C A=out.amplitude(ap,T);
     if(T==47)return {numerator,norm(A)};
     // Save complex amplitude separately to avoid interpolating the quotient.
     last=A;
     return {numerator,norm(A)};
   }
   return {g*(Aterm/(q*f)-heat),g*(Aterm/(q*f)+p/2)};
 }
 C last;
};
int order(B M,B tol,int base){
 int n=max(8,int((log(10*M/tol)/log(B(base))).guess())+1);
 require(n<700&&10*M<tol*powi(B(base),n));return n;
}
struct Rule{
 V x,y;
 Rule(int n):x(n),y(n){for(int i=0;i<n;i++)arb_hypgeom_legendre_p_ui_root(x[i].x,y[i].x,n,i,bits);}
};
const Rule& leg(int n){
 thread_local map<int,Rule> cache;
 return cache.try_emplace(n,n).first->second;
}
struct Poly{
 V v;
 B loss;
 B eval(B t){
    B b,d;
    for(int j=int(v.size())-1;j>=1;j--){B tmp=v[j]+2*t*b-d;d=b;b=tmp;}
    return v[0]+t*b-d;
 }
 B coeff(B R,bool df=false){
   B h;
   for(int j=int(v.size())-1;j>=int(df);j--) h=h*R+bound(v[j])*(df?j*j:1);
   return upper(h);
 }
 void transform(V& tab,B tol){
   int n=v.size();V z(n);loss=tol;
   for(int i=0;i<n;i++){
     B y;
     for(int j=0;j<n;j++)arb_addmul(y.x,v[j].x,tab[(i*(2*j+1))%(4*n)].x,bits);
     y=y*(i?2:1)/n;
     loss=loss+radius(y);z[i]=center(y);
   }
   while(z.size()>2&&bound(z.back())<tol/100){loss=loss+bound(z.back());z.pop_back();}
   v=std::move(z);
 }
};
struct Panel{
 Row row;
 B w,r;
 int kind;
 Poly X,Y,F;
 B goal;
 B rational(B mid,B width,int depth=0){
   B L=lower(sqrt(sqr(X.eval(mid))+sqr(Y.eval(mid))));
   B u=5*width/3,R=1+u+sqrt(u*(2+u));
   B d=u*(X.coeff(R,true)+Y.coeff(R,true)),e=X.loss+Y.loss;
   if(!(L>4*e)){cerr<<"DENFAIL "<<row.l<<" "<<w.str(6)<<" L="<<L.str()<<" e="<<e.str()<<endl;require(false);}
   if(!(L>2*d)){
      require(depth<22);
      return rational(mid-width/2,width/2,depth+1)+rational(mid+width/2,width/2,depth+1);
   }
   B M=(1+F.coeff(R))/sqr(L-d);
   int n=order(M,goal,9);auto& g=leg(n);
   B q,v;
   for(int i=0;i<n;i++){
      B x=mid+width*g.x[i],y=g.y[i]/(sqr(X.eval(x))+sqr(Y.eval(x)));
      q=q+y;v=v+y*F.eval(x);
   }
   B delta=sqr((L-d)/(L-d-e))-1;
   return width*err(v,goal+(bound(q)+goal)*(F.loss*(1+delta)+delta*F.coeff(1)));
 }
 B compute(){
   auto& s=row.s;
   B rad=5*r/3,c=s.a*w,dv=s.a*rad*(4+2*s.a*(w+rad));
   B E=sph(row.l,row.m,c).E,gap=fr(row.l,3);
   require(dv<gap);
   B g=upper(sqr(1+bound(E)+gap+4*(c+rad)+sqr(c+rad))*gap/(gap-dv));
   auto [M,A]=row.data(w,rad,inflate(C(E),dv),g,kind,true);
   goal=s.near?decimal("8e-16"):decimal("1e-10");
   if(kind){
     B tol=kind==2?sqr(goal)/100:goal;
     int n=order(kind==2?sqr(M):M,tol,9);
     auto& gl=leg(n);B main,aux;
     for(int i=0;i<n;i++){
       B z=w+r*gl.x[i];auto ev=sph(row.l,row.m,s.a*z);
       auto [h,j]=row.data(z,0,C(ev.E),ev.g,kind);
       main=main+gl.y[i]*(kind==2?sqr(h):h);aux=aux+gl.y[i]*j;
     }
     if(kind==2)return err(zero,r*sqrt(2*(bound(main)+tol)));
     B X=PI()*(2*(1+s.d)*(w-r)-row.m*s.a)/s.d;
     require(X>0);
     return r*err(main,tol+2*(bound(aux)+tol)/expm1(X));
   }
   B eps=goal/100;
   int n=order(large(M,A),eps,3);
   V tab(4*n);
   for(int i=0;i<4*n;i++)arb_cos_pi(tab[i].x,fr(i,2*n).x,bits);
   for(int j=0;j<n;j++){
     B z=w+r*tab[2*j+1];auto ev=sph(row.l,row.m,s.a*z);
     auto val=row.data(z,0,C(ev.E),ev.g,0);
     X.v.push_back(row.last.real());Y.v.push_back(row.last.imag());F.v.push_back(val.first);
   }
   for(Poly* p:{&X,&Y,&F})p->transform(tab,eps);
   return r*rational(0,1);
 }
};
void split(vector<Panel>& work,Row row,B x,B y,int mode){
 B w=(x+y)/2,r=(y-x)/2,u=5*r/3;
 auto s=row.s;
 if(s.a*u*(4+2*s.a*(w+u))<fr(29*row.l,100)&&u<s.k*fr(7,10)
    &&(mode?2*(1+s.d)*(w-u)>row.m*s.a:(u<w*fr(5,8)&&2*(1+s.d)*u<fr(17,20)*s.d))){
    work.push_back({row,w,r,mode});return;
 }
 require(r>decimal("1e-9"));
 split(work,row,x,w,mode);split(work,row,w,y,mode);
}
void compute(string arg,int n,bool justsoft){
 Spin s(arg);
 require(s.near?bound(s.a-decimal("0.949211779505"))<decimal("1e-10"):arg=="0.8");
 cout<<"BEGIN "<<arg<<endl;
 B soft;
 for(int l=2;l<=20;l++){
   B w=2*s.o;
   auto ang=sph(l,2,s.a*w);
   Row row{s,l,2};
   auto [x,y]=row.data(w,0,C(ang.E),ang.g,0,false,47);
   if(has0(y))cerr<<"bad denominator "<<x.str()<<" "<<y.str()<<endl;
   B t=x/y;
   cout<<"soft "<<l<<" "<<t.str(19)<<endl;
   soft=soft+t;
 }
 soft=err(soft,decimal("2.907e-17"))/(2*PI()*s.d);
 cout<<"SHIFT "<<arg<<" "<<soft.str(23)<<endl;
 require(radius(soft)<decimal("2e-17"));
 require(s.near?(soft>decimal(".38192")&&soft<decimal(".38193")):(soft>decimal("1.792755578459745")&&soft<decimal("1.792755578459746")));
 if(justsoft)return;
 vector<Panel> work;
 int starts[2][8]={{550,550,850,50000,106000,150000,210000,275000},{10,70,200,5500,23000,43000,71000,110000}};
 int ends[2][8]={{640,640,560,560,480,480,410,370},{360,360,360,310,310,260,260,210}};
 for(int l=2;l<=9;l++){
   Row row{s,l,2};
   B x=fr(starts[s.near][l-2],100000),y=fr(ends[s.near][l-2],100);
   B z=small(y,(2*s.a+(s.near?36:17)*s.d/PI())/(2*(1+s.d)));
   if(z>x)split(work,row,x,z,0);
   if(y>z)split(work,row,large(x,z),y,1);
   if(l<6)split(work,Row{s,l,-2},l<4?zero:(l==4?fr(1,2):fr(11,10)),(!s.near&&l<4)?fr(22,10):fr(14,10),2);
 }
 cout<<"PLAN "<<work.size()<<endl;
 atomic<int> index{0};mutex lock;
 V rows(work.size());vector<thread> team;
 for(int j=0;j<n;j++)team.emplace_back([&]{
   for(int i;(i=index++)<int(work.size());){
     auto& p=work[i];rows[i]=p.compute()*s.f;
     require(arb_is_finite(rows[i].x));
     lock_guard<mutex> guard(lock);
     cout<<"P "<<i<<" "<<p.row.l<<" "<<p.row.m<<" "<<p.kind<<" "<<p.w.str(10)<<" "<<p.r.str(10)<<" "<<rows[i].str(19)<<endl;
   }
   flint_cleanup();
 });
 for(auto& t:team)t.join();
 B c;
 for(auto& x:rows)c=c+x;
 cout<<"COMPACT "<<c.str(22)<<endl;
 c=err(c,s.near?decimal("4.59e-14"):decimal("2.342e-5"));
 cout<<"RESULT "<<arg<<" "<<c.str(23)<<" "<<(c-soft).str(23)<<" "<<lower(c).str(25)<<" "<<upper(c).str(25)<<" "<<lower(c-soft).str(25)<<" "<<upper(c-soft).str(25)<<endl;
}
int main(int argc,char**argv){
 flint_set_num_threads(1);
 bits=320;
 int n=atoi(argv[1]);require(n>=0&&n<=4);
 cout<<"FLINT "<<flint_version<<" prec "<<bits<<" workers "<<n<<endl;
 for(int j=2;j<argc;j++)compute(argv[j],n,n==0);
 flint_cleanup_master();
 return 0;
}
