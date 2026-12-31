// Standalone FLINT tests. All numbers, including real numbers, use complex balls.
// The only reference inputs are comparison thresholds transcribed from the paper and logs.
#include <flint/acb.h>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <vector>
#include <cstdint>
static long bits=320;
static void demand(bool ok,const char* msg){ if(!ok){std::fprintf(stderr,"FAILED %s\n",msg);std::exit(2);} }
struct Ball{
  acb_t val;
  Ball(long n=0){acb_init(val);acb_set_si(val,n);}
  Ball(const Ball& x){acb_init(val);acb_set(val,x.val);}
  Ball& operator=(const Ball& x){acb_set(val,x.val);return *this;}
  ~Ball(){acb_clear(val);}
  arb_ptr real(){return acb_realref(val);}
  arb_srcptr real()const{return acb_realref(val);}
  void show(int n=14)const {acb_printn(val,n,0);std::printf(" ");}
  friend Ball operator+(Ball x,const Ball& y){acb_add(x.val,x.val,y.val,bits);return x;}
  friend Ball operator-(Ball x,const Ball& y){acb_sub(x.val,x.val,y.val,bits);return x;}
  friend Ball operator*(Ball x,const Ball& y){acb_mul(x.val,x.val,y.val,bits);return x;}
  friend Ball operator/(Ball x,const Ball& y){acb_div(x.val,x.val,y.val,bits);return x;}
  Ball operator-() const {Ball x;acb_neg(x.val,val);return x;}
  friend bool operator<(const Ball& x,const Ball& y){
    demand(acb_is_real(x.val)&&acb_is_real(y.val),"order real"); return arb_lt(x.real(),y.real());
  }
};
Ball rat(long a,long b){return Ball(a)/b;}
Ball dec(const char* x){Ball v;demand(arb_set_str(v.real(),x,bits)==0,"decimal");return v;}
Ball I(){Ball v;acb_onei(v.val);return v;}
Ball pi(){Ball v;acb_const_pi(v.val,bits);return v;}
Ball span(Ball a,Ball b){Ball v;acb_union(v.val,a.val,b.val,bits);return v;}
Ball sq(Ball z){acb_sqr(z.val,z.val,bits);return z;}
Ball real(Ball z){Ball v;arb_set(v.real(),z.real());return v;}
Ball imag(Ball z){Ball v;arb_set(v.real(),acb_imagref(z.val));return v;}
Ball mag(Ball z){Ball v;acb_abs(v.real(),z.val,bits);return v;}
Ball high(Ball z){Ball v;demand(acb_is_real(z.val)&&acb_is_finite(z.val),"real endpoint");arb_get_ubound_arf(arb_midref(v.real()),z.real(),bits);return v;}
Ball low(Ball x){return -high(-x);}
Ball maxb(Ball x,Ball y){return high(x)<high(y)?high(y):high(x);}
Ball norm(Ball z){return high(mag(z));}
Ball expb(Ball z){acb_exp(z.val,z.val,bits);return z;}
Ball root(Ball z){acb_sqrt(z.val,z.val,bits);return z;}
Ball sinb(Ball z){acb_sin(z.val,z.val,bits);return z;}
Ball cosb(Ball z){acb_cos(z.val,z.val,bits);return z;}
Ball logb(Ball z){acb_log(z.val,z.val,bits);return z;}
Ball power(Ball z,int n){acb_pow_ui(z.val,z.val,n,bits);return z;}
Ball widen(Ball z,Ball r){acb_add_error_arb(z.val,r.real());return z;}
const int budget[]={62000,23000,7500,2250,580,120,26,52,84,120,154,188,222,256,295,330,370,415,470,545};
const long ceiling[]={5800000,4700000,4000000,3500000,3200000,2900000,2900000,3000000,3200000,3500000,5400000,9400000,16400000,29000000,50000000,88000000,155000000,274000000,480000000,850000000};
// Direct matching at an independent point on the ray. Expand in h-e itself.
// Bound the residual of the whole polynomial, then match by Abel's identity.
Ball connection(Ball p,Ball t,Ball beta,Ball eps){
 const int N=96,J=540;
 Ball e=eps/2,R=rat(2,25),u=R*(1-I())/root(2),h=e+u,z=1/h;
 Ball R0=1+e*(p+e*t), it=I()*t;
 auto diag=[&](int n){return beta+(2*n*n-6*n+3)*e+(3-2*n)*I()*(p/2+e*t);};
 auto raise=[&](int n){return (n-3)*(n-1-it);};
 std::vector<Ball> a(N+1);a[0]=1;
 for(int n=0;n<N;n++){
   Ball res=diag(n)*a[n];
   if(n)res=res+raise(n-1)*a[n-1];
   a[n+1]=res/((n+1)*(I()*R0+(1-n)*sq(e)));
 }
 Ball w=a[N],dw;
 for(int n=N-1;n>=0;--n){dw=w+u*dw;w=a[n]+u*w;}
 Ball K=norm(diag(N)*a[N]+raise(N-1)*a[N-1])+R*norm(raise(N)*a[N]);
 Ball delta=1/(R+e)+p/root(2)-(3*mag(1+it)*(R+e)+mag(beta+3*I()*p/2))/N;
 demand(12<delta,"first contact");
 Ball tail=K*power(R,N)/12;
 w=widen(w,tail/N);dw=widen(dw,tail/R);
 // Frobenius series of index lambda at the other end, evaluated by Horner.
 Ball lam=2-it;
 std::vector<Ball> c(J+1);c[0]=1;
 for(int n=0;n<J;n++){
   Ball s=n+lam;
   Ball rhs=(beta+I()*p*(s-rat(3,2))+s*(3-s)*e)*c[n];
   if(n)rhs=rhs+I()*(s-4)*c[n-1];
   c[n+1]=-rhs/((n+1)*(s+1));
 }
 Ball y=c[J],dy=(J+lam)*y;
 for(int n=J-1;n>=0;n--){y=c[n]+z*y;dy=(n+lam)*c[n]+z*dy;}
 Ball M=maxb(norm(c[J]*power(z,J)),norm(c[J-1]*power(z,J-1)));
 demand(norm(z)<13 && norm(p)<9 && norm(t)<2 && norm(beta)<15 && norm(e)<dec("1e-7"),"tail parameters");
 // For j>540 the sum of recurrence moduli is <.6, use .75.
 y=widen(y,6*M);dy=widen(dy,(6*J+90)*M);
 Ball phase;
 for(int n=0;n<18;n++)
    phase=phase+power(e*z,n)*(((1+it)*e+I()*p)*z/(n+1)+I()*z*z/(n+2));
 Ball A=root(R0*(R0*R0+power(e,4)));
 return A*expb(widen(phase,dec("1e-95")))*power(z,3)*(w*dy+(h*dw-3*w)*y)/lam;
}
void samples(){
 bits=768;
 for(int regime=0;regime<2;regime++){
   int count=0;Ball top;
   for(int j=0;j<20;j++){
     Ball beta=j-rat(11,2),eps=regime?dec("1e-13"):dec("1e-7"),worst;
     for(int k=0;k<(regime?16:3);k++)for(int s=-1;s<=1;s++){
       Ball p=regime?rat(2*k+1,4):k*rat(185,200000),t=s*rat(3,2);
       Ball sep=norm(connection(p,t,beta,eps)-connection(p,t,beta,0));
       Ball bound=regime?eps*ceiling[j]:eps*budget[j]+dec("1e-6");
       demand(sep<bound,"sample envelope");
       worst=maxb(worst,sep/bound);count++;
     }
     std::printf("point fraction regime=%d beta=%d ",regime,j-6);worst.show();puts("");
     top=maxb(top,worst);
   }
   std::printf("endpoint comparisons %d max fraction ",count);top.show();puts("");
 }
}
// Independent propagation on panels with fixed ratio 255/256 and 384 inner steps.
// Subtract the equations AFTER division, eliminating all second-derivative forcing.
struct Bound {Ball size,der;};
Ball volterra(int ix,int j,Ball sw){
 Ball pl=rat(ix,2),p=span(pl,pl+rat(1,2)),t=span(rat(-3,2),rat(3,2)),b=span(j-6,j-5);
 const Ball ray=(1+I())/root(2),fuzz=dec("1e-8"),infl=dec(".5000001");
 Bound base{2,dec(".01")},difference{100,10};
 Ball exponent=norm(b)*dec(".0112");
 auto poly=[&](Ball z){return t+z*(p+z);};
 auto sigma=[&](Ball z){return (3*(p+2*z)/2+I()*b)/poly(z);};
 Ball right=100;
 while(sw<right){
   Ball left=high(right*255/256); if(left<sw)left=sw;
   Ball length=right-left,r=span(left,right),z=ray*r,P=poly(z),s=sigma(z);
   Ball V=norm((z*s-1)*s+z*(3-s*(p+2*z))/P)+fuzz;
   Ball rate=high(real((2*z*s-1+I()*P)/r))+fuzz;
   Ball E=high(expb(rate*length));
   Ball L=length*maxb(E,1),K=L*length/2;
   if(rate<dec("-1e-6")||dec("1e-6")<rate){
      L=high((expb(rate*length)-1)/rate);
      K=high((expb(rate*length)-1-rate*length)/sq(rate));
   }
   auto advance=[&](Bound& f,Ball forcing){
     Ball den=left-K*V;demand(0<den,"outer denominator");
     Ball m=high(((f.size+L*f.der)*left+K*forcing)/den);
     Ball src=(V*m+forcing)/left;
     Ball sup=high(maxb(E,1)*f.der+L*src);
     f={m,high(E*f.der+L*src)};
     return sup;
   };
   Ball maxder=advance(base,0);
   advance(difference,infl*right*(norm(1+I()*P)*maxder+norm(s)*base.size));
   exponent=high(exponent+imag(b*ray/P)*length);
   right=left;
 }
 Ball z=ray*sw,amp=norm(poly(z)),gauge=high(amp*root(amp)*expb(exponent));
 // The phase factor and gauge are common, no derivative of a gauge is needed.
 for(Bound* f:{&base,&difference})*f={high(gauge*f->size),high(gauge*(f->der+norm(sigma(z))*f->size)/sw)};
 Ball step=sw/384,inflate=high(expb(step*fuzz));
 for(int n=384;n>=1;n--){
    Ball h=n*step,l=(n-1)*step,zz=ray*span(l,h),Q=norm(b-3*I()*(zz+p/2)),U=Q+fuzz;
    Ball D=high(inflate*expb(-step*((h+l)/2+pl/root(2))));
    auto inner=[&](Bound& f,Ball forcing){
       Ball K=inflate*step*step/(2*h),den=1-K*U;demand(0<den,"inner denominator");
       Ball m=high((f.size+inflate*(l+h)*step*f.der/2+K*forcing)/den);
       Ball rhs=forcing+U*m;
       Ball sup=high(inflate*(h*f.der+step*rhs/h));
       f={m,n==1?Ball():high(D*f.der+inflate*step*rhs/(h*l))};
       return sup;
    };
    Ball J=inner(base,0);
    inner(difference,infl*h*(norm(1+I()*poly(zz))*J+Q*base.size));
 }
 return difference.size;
}
void allIV(){
 bits=192;Ball top;
 for(int j=0;j<20;j++){
   Ball worst;int index=-1;
   for(int i=0;i<16;i++){
      Ball a=volterra(i,j,rat(5,2));
      if(!(a<ceiling[j]))a=volterra(i,j,3);
      if(worst<a){worst=a;index=i;}
      if(!(a<ceiling[j])){std::printf("failed i=%d j=%d ",i,j);a.show();puts("");}
      demand(a<ceiling[j],"independent IV");
   }
   std::printf("IV beta=%d 16 cells maximum at i=%d ",j-6,index);worst.show();std::printf("limit %ld\n",ceiling[j]);
   top=maxb(top,worst/ceiling[j]);
 }
 std::printf("320 independent IV bounds, max fraction ");top.show();puts("");
}
// Neumann lower and Dirichlet upper comparison by piecewise constant
// enclosures of the exact finite potential. No Hermite expansion here.
struct Flow{
 Ball y,dy;
 void move(Ball q,Ball dx){
   Ball b=q*dx*dx;
   demand(norm(b)<rat(1,1000),"panel phase");
   Ball c=1,s=1;
   for(int n=6;n>=1;--n){
     c=1+b*c/(2*n*(2*n-1));
     s=1+b*s/(2*n*(2*n+1));
   }
   Ball err=dec("1e-30");
   arb_add_error(c.real(),err.real());arb_add_error(s.real(),err.real());
   Ball x=y*c+dy*s*dx;
   dy=dy*c+q*y*s*dx;y=x;
 }
};
void angular(int id,Ball lo,Ball hi){
 const int N=32768;
 Ball a=dec("1e-8"),d=root(1-sq(a)),h=(1+d)/2,D=d*h;
 Ball scale=id<800?rat(1,2):Ball(1);
 Ball p=id<800?power(scale,3):sq(rat(2*(id-800)+1,1000));
 Ball k=id<800?rat(2*id-1399,200)*sq(scale):Ball(1);
 Ball initial;
 if(id>=800){Ball z=-a/p;acb_asin(initial.val,z.val,bits);}
 Ball alpha=a/root(p*scale*D),dx=rat(8,N);
 Flow below{1,0},above{0,1};bool crossed=false;
 for(int n=0;n<N;n++){
   Ball t=initial+alpha*span(n*dx-4,(n+1)*dx-4);
   Ball z=sinb(t),c2=1-sq(z),y=p*z/a;
   Ball op=(sq(d*(sq(h*y)-k)+2*a*z)/c2+sq(a)*(7-1/c2)/4)/(p*D*scale)+8*h*y/scale;
   below.move(low(op)-lo,dx);
   demand(0<below.y,"Neumann zero");
   if(!crossed){above.move(high(op)-hi,dx);crossed=above.y<0;}
 }
 std::printf("finite ground slab %d lo hi, end Neumann slope, Dirichlet crossing: ",id);
 lo.show();hi.show();below.dy.show();std::printf("%d\n",int(crossed));
 demand(0<below.dy && crossed,"two-sided ground state");
}
void slabs(){
 bits=256;
 // comparison endpoints moved strictly inward from the displayed Arb balls
 angular(0,dec("51.572"),dec("51.715"));
 angular(500,dec("3.260"),dec("3.314"));
 angular(700,dec("-4.616"),dec("-4.582"));
 angular(799,dec("-7.121"),dec("-7.089"));
 angular(800,dec("-6.0029"),dec("-5.9971"));
 angular(1000,dec("-6.229"),dec("-6.2232"));
 angular(1299,dec("-7.1178"),dec("-7.1119"));
}
// Evaluate both singular-value roots directly with a different mesh.
// Positive G uses rationalization before interval evaluation.
Ball contour(Ball rho,Ball tau,Ball h,Ball m,Ball k){
 const int N=4096;
 Ball total;
 for(int n=0;n<N;n++){
   Ball u=span(rat(n,1024),rat(n+1,1024))+I()*h;
   Ball Z=sq(sinb(k*u)/k)/2,S=sinb(2*k*u)/(2*k);
   Ball f=(tau+Z*(rho+Z))/S, df=rho+2*Z-f*cosb(2*k*u)/S;
   Ball F=real(f),G=imag(f),L=1+sq(F)+sq(G);
   Ball a=2*sq(G)/L,B2=L-a;
   demand(0<B2,"positive frame");
   Ball Lp=2*(F*real(df)+G*imag(df));
   Ball derivative=Lp*(1+a/L)-4*G*imag(df)/L;
   Ball penalty=sq(m*derivative)/(4*B2);
   Ball r=2*sq(G)-a-2*I()*F*G;
   for(long sign:{-1L,1L}){
      Ball e=sq(m)*(9*sq(k)-15/(4*sq(S)))+sign*4*I()*m*df;
      Ball raw=(sq(mag(r-e))+penalty)/B2;
      Ball v=root(high(raw)),term=2*G-v;
      if(rat(1,2)<G){
         Ball num=4*sq(G)-sq(a)+2*(real(r)*real(e)+imag(r)*imag(e))-sq(mag(e))-penalty;
         term=num/(B2*(2*G+root(raw)));
      }
      total=total+low(term);
   }
 }
 return low(total/2048+pi()*tau);
}
void contours(){
 bits=192;
 struct Probe{int i,j,height,price;};
 for(Probe p:std::array<Probe,5>{{{0,-44,55,-5165},{0,-1,66,3501},{0,0,66,3585},{16,-44,66,-2916},{131,-44,142,-6275}}}){
    Ball m=rat(1,10);
    Ball cost=contour(rat(2*p.i+1,80),rat(2*p.j+1,200),rat(p.height,100),m,rat(1,200));
    std::printf("compact integral i=%d j=%d lower, reference ",p.i,p.j);cost.show();rat(p.price,10000).show();puts("");
    demand(rat(p.price,10000)<cost,"raw spot");
 }
 for(int d:{9,20}){
   Ball cost=contour(rat(1,80),-rat(1,200),dec(".66"),rat(1,d),rat(1,200))+pi()/200;
   std::printf("effective probe threshold %d ",d);cost.show();puts("");
   demand((d==9?dec(".30303"):dec(".65894"))<cost,"effective spot");
 }
}
int main(){
 setbuf(stdout,nullptr);puts(FLINT_VERSION);
 contours();slabs();allIV();samples();flint_cleanup();return 0;
}
