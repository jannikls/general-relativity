#include "real.hpp"
// Taylor expansion of a scalar pivot (quadratic term includes 1/2).
struct T{
 R f,d,q;
 T(R x=0,R y=0,R z=0):f(x),d(y),q(z){}
 T operator+(const T& b)const{return {f+b.f,d+b.d,q+b.q};}
 T operator-(const T& b)const{return {f-b.f,d-b.d,q-b.q};}
 T operator*(const T& b)const{return {f*b.f,d*b.f+f*b.d,q*b.f+d*b.d+f*b.q};}
 T inverse()const{R a=1/f,b=d*a;return {a,0-b*a,(sq(b)-q*a)*a};}
};
struct Spectrum{
 int L,n=0;
 vector<int> shell;
 struct Item{int i,j;R c;bool quadratic;};
 vector<Item> coeff;
 Spectrum(int last):L(last){
  map<pair<int,int>,int> index;
  for(int l=0;l<=L;l++)for(int m=2;m>=0;--m)if(l>=m&&(l-m)%2==0){
   index[{l,m}]=n++;shell.push_back(l);
  }
  for(auto p:index){
   int l=p.first.first,m=p.first.second;
   int i=p.second;
   auto link=[&](int k,int j,R v){auto it=index.find({k,j});if(it==index.end())return;
    int h=it->second;check(abs(h-i)<=4,"band");coeff.push_back({min(i,h),max(i,h),v,j==m});};
   // Project cos(theta) twice through the intervening odd subspace.
   auto up=[&](int k){return sqrt(frac((k-m+1)*(k+m+1),(2*k+1)*(2*k+3)));};
   link(l,m,sq(up(l))+sq(up(l-1)));
   link(l+2,m,up(l)*up(l+1));
   if(m>0){
    int g=m==1?12:4;
    link(l-1,m-1,sqrt(frac(g*(l+m)*(l+m-1),(2*l-1)*(2*l+1))));
    link(l+1,m-1,0-sqrt(frac(g*(l-m+1)*(l-m+2),(2*l+1)*(2*l+3))));
   }
  }
 }
 R loss(R c){return sq(c*(4+c))/((L+2)*(L+1)-4*c);}
 T pivot(T c,T shift,R tax=0,bool* good=nullptr){
  vector<array<T,5>> row(n);
  for(int i=0;i<n;++i){int k=shell[i];row[i][0]=T(k*(k+1)-(k+2>L?tax:R(0)))+shift;}
  auto c2=c*c;
  for(auto&v:coeff)row[v.i][v.j-v.i]=row[v.i][v.j-v.i]+(v.quadratic?c2:c)*T(v.c);
  if(good)*good=true;
  for(int i=n-1;i>0;--i){
   if(!(row[i][0].f>0)){
    if(good){*good=false;return T();}
    throw runtime_error("complement");
   }
   T inv=row[i][0].inverse();
   for(int a=max(i-4,0);a<i;a++){
    T s=row[a][i-a]*inv;
    for(int b=a;b<i;b++)row[a][b-a]=row[a][b-a]-s*row[b][i-b];
   }
  }
  return row[0][0];
 }
 R nu(R c,R seed=0,bool rough=false){
  R x=seed;
  if(!x.sign()){
   R l=0,h=4*c+1;
   for(int j=0;j<9;j++){
    R m=center((l+h)/2);bool ok;
    auto t=pivot(c,m,0,&ok);
    if(ok&&t.f>0)h=m;else l=m;
   }
   x=h;
  }
  for(int j=0;j<(rough?4:8);j++){T t=pivot(c,T(x,1));x=center(x-t.f/t.d);}
  R pad(rough?"1e-11":prec==256?"1e-70":"1e-124");
  check(pivot(c,x-pad).f<0&&pivot(c,x+pad,loss(c)).f>0,"nu at "+c.str());
  return grow(x,pad);
 }
};
void global(){
 Spectrum tight(42),far(13);
 R c("0.648"),s("0.72");
 auto test=[](Spectrum& a,R c,R s,R pen,bool*ok=nullptr){
  T x(c,1);return a.pivot(x,T(frac(1,4))+x*x*T(1/sq(s)),pen,ok);};
 for(int i=0;i<10;i++){
  T v=test(tight,c,s,0);
  R mass2=sq(c/s);
  T z=tight.pivot(c,T(mass2+frac(1,4),1));
  s=center(s+v.f*s/(2*z.d*mass2));
  T u=test(tight,c,s,0);c=center(c-u.d/(2*u.q));
 }
 R step("5e-61"),h=s+step,l=s-step,edge=frac(1,1024),a=center(c-edge),b=center(c+edge),p=tight.loss(1);
 T v=test(tight,c,l,p);
 check(test(tight,c,h,0).f<0&&v.f>sq(v.d)/4,"onset");
 for(auto t:{l,h})check(test(tight,span(a,b),t,p).q>1,"curvature");
 T z=test(tight,c,h,p);
 check(sup(z.d)<R("1e-29")&&sup(z.f)<R("1e-57"),"localization");
 int cnt=0;
 auto cover=[&](auto&& rec,R x,R y,int depth)->void{
  check(depth<45,"cover");bool ok;R penalty=far.loss(y);
  T z=test(far,span(x,y),h,penalty,&ok);
  if(ok&&(z.f>0||test(far,(x+y)/2,h,penalty).f>sup(z.d)*(y-x)/2)){cnt++;return;}
  R m=center((x+y)/2);rec(rec,x,m,depth+1);rec(rec,m,y,depth+1);
 };
 cover(cover,0,a,0);cover(cover,b,4,0);
 cout<<"MIN "<<grow(s,step).str(62)<<" "<<(grow(c,R("1e-28"))/grow(s,step)).str(32)<<" "<<cnt<<endl;
 Spectrum grid(15);
 // Convex secants on 0.0008 cells, including both endpoints of the band.
 R dx=frac(1,1250),last=grid.nu(424*dx,1,true),low=1;
 for(int i=425;i<3020;i++){
  R a=i*dx,b=a+dx,y=grid.nu(a,center(last),true);
  R deriv=(y-last)/dx-3*dx,g=3+4*(y-sq(b)),B=g*a*deriv/2+(2*y-11)*sq(span(a,b));
  check(deriv>0&&g>0&&B>R(".02"),"drift");
  if(B<low)low=B;
  last=y;
 }
 cout<<"BAND 2595 "<<low.str(8)<<endl;
}
R lg(R re,R im){
 acb_t z;acb_init(z);acb_set_arb_arb(z,re.a,im.a);acb_lgamma(z,z,prec);
 R r;arb_set(r.a,acb_imagref(z));acb_clear(z);return r;
}
constexpr long Z=72;
struct Phase{
 R mu,s,angle,theta;
 Phase(Spectrum& op,string label):mu(label){
  R v=op.nu(mu),d=v-sq(mu);s=sqrt(d-frac(1,4));check(s>0&&s<1,"sigma");
  // Duplication and two recurrences remove the log gamma at -2 i sigma.
  R ar,br;
  R half=frac(1,2),three=frac(3,2);
  arb_atan2(ar.a,s.a,half.a,prec);arb_atan2(br.a,s.a,three.a,prec);
  theta=lg(1,0-s)+pi()/2-2*s*log(R(2))-lg(half,0-s)+ar+br;
  acb_t p,q,prev,x,y,F,D,w,b,tmp;
  for(auto z:{p,q,prev,x,y,F,D,w,b,tmp})acb_init(z);
  acb_set_arb_arb(p,frac(-5,2).a,s.a);acb_one(x);acb_one(F);acb_set(D,p);
  int N=prec==256?486:606;
  for(int k=1;k<N;k++){
   acb_add_ui(q,p,k,prec);
   acb_add_ui(w,q,2,prec);acb_mul(w,w,x,prec);acb_mul_arb(w,w,(2*Z*mu).a,prec);
   acb_add_ui(b,q,4,prec);acb_mul(b,b,prev,prec);acb_mul_ui(b,b,Z*Z,prec);
   acb_add(y,w,b,prec);
   acb_set_arb_arb(tmp,R(k).a,(2*s).a);acb_mul(tmp,tmp,q,prec);acb_mul_ui(tmp,tmp,k,prec);
   acb_div(y,y,tmp,prec);acb_add(F,F,y,prec);acb_addmul(D,q,y,prec);
   acb_swap(prev,x);acb_swap(x,y);
  }
  R e,f;acb_abs(e.a,x,prec);acb_abs(f.a,prev,prec);R pad=12*N*(sup(e)+sup(f));
  R rot=s*log(Z/mu);acb_set_arb_arb(b,cos(rot).a,sin(rot).a);
  auto ray=[&](int slope){
   acb_mul_ui(w,F,slope,prec);acb_add(w,w,D,prec);acb_mul(w,w,b,prec);acb_add_error_arb(w,pad.a);
   R a;arb_atan2(a.a,acb_realref(w),acb_imagref(w),prec);return a;
  };
  angle=span(ray(Z/2),ray(2*Z));
  for(auto z:{p,q,prev,x,y,F,D,w,b,tmp})acb_clear(z);
  check(radius(angle)<R("1e-48")&&radius(theta)<R("1e-55"),"phase");
  R h("1e-33");
  R dv=span((v-op.nu(mu-h))/h-h,(op.nu(mu+h)-v)/h+h);
  R slope=0-pi()*(mu*dv/2+sq(mu)*(2*v-11)/(4*d+3))/(2*s*sq(s));
  cout<<"PH "<<label<<" "<<s.str(51)<<" "<<angle.str(51)<<" "<<theta.str(51)<<" "<<slope.str(32)<<endl;
 }
 R E(int n)const{return exp((0-n*pi()-angle-theta)/s)/2;}
};
// Scalar differentiated equation. State (f,y f',y^2 f'') at ordinary points.
using Triple=array<R,3>;
using Transfer=array<Triple,3>;
Triple applyTo(const Transfer& W,const Triple& v){
 Triple y;
 for(int k=0;k<3;k++)for(int i=0;i<3;i++)arb_addmul(y[i].a,W[k][i].a,v[k].a,prec);
 return y;
}
Transfer compose(const Transfer& left,const Transfer& right){
 Transfer ans;for(int k=0;k<3;k++)ans[k]=applyTo(left,right[k]);return ans;
}
struct Local{
 R a,c,b,q,P,D,D2;
 Local(R u,R d,R y,R eps):a(1-sq(eps/y)),c(6+d-u*y*(2+y)),b(2*u*y*(1+y)),q(u*sq(y)){
  R w1=0-4*u*d*y,w2=2*q*(2*u-2-d),w3=4*u*y*q,w4=sq(q);
  P=d*(2+d)+6*u*sq(eps)+w1+w2+w3+w4;
  D=w1+2*w2+3*w3+4*w4;
  D2=2*w2+6*w3+12*w4;
 }
 Triple start(R g){
  check(P>0,"outer P");
  return {1,g,((D*(4+a*g)-a*D2)/P-6*g-c)/a};
 }
 Triple series(R t,Triple data,bool horizon,int N){
  R r=2*sup(t),r2=sq(r);
  R bound=2*r*(1+frac(1,N))+r2*(1+frac(5,N-3)+(sup(c)+2*r*sup(b)+3*r2*sup(q))/((N-1)*(N-2)));
  if(horizon)check(bound-2*r*(1+frac(1,N))<2*r,"horizon majorant");
  else check(bound<a,"ordinary majorant "+bound.str()+" "+a.str());
  R h=sq(t),h3=h*t*b,h4=sq(h)*q;
  R u[4];u[0]=data[0];u[1]=t*data[1];u[2]=h*data[2]/2;
  R f=u[0]+u[1],g=u[1],w=0,last=0;
  if(!horizon){f=f+u[2];g=g+2*u[2];w=2*u[2];}
  for(long n=3;n<N;n++){
   long j=n-2;
   R v=h3*n*u[(n-3)%4]+h4*(n+2)*u[n%4]-h*j*(c+j*(j+5))*u[j%4];
   if(horizon)v=v/(t*(2*(n-1)*j*(n+1)));
   else v=(v-t*(2*(n-1)*j*(n+1))*u[(n-1)%4])/(a*(n*(n-1)*j));
   long k=horizon?n-1:n;
   u[k%4]=v;
   f=f+v;g=g+k*v;w=w+(k*(k-1))*v;
   if(n>=N-4)last=last+sup(v);
  }
  R ratio=(1+t)/t;
  return {grow(f,last),ratio*grow(g,(N+1)*last),sq(ratio)*grow(w,(N*N+N+2)*last)};
 }
 Triple inner(int N,R t){
  check(P>0,"horizon P");
  return series(t,{1,(4*D/P-c)/6,0},true,2*N);
 }
};
int order(){return prec==256?148:218;}
Transfer propagate(R u,R d,R e,R y,R stop,bool unit=false){
 vector<Transfer> list;
 while(stop<y){
  R next=y*(y>3*(unit?R(1):e)?frac(5,6):frac(11,12));
  if(!(stop<next))next=stop;
  Local loc(u,d,unit?y*e:y,e);if(unit)loc.a=1-1/sq(y); Transfer w;
  for(int j=0;j<3;j++){Triple basis;basis[j]=1;w[j]=loc.series(next/y-1,basis,false,order());}
  list.push_back(w);y=next;
 }
 check(!list.empty(),"empty path");
 while(list.size()>1){
  int j=0;for(size_t k=0;k<list.size();k+=2)
   list[j++]=k+1<list.size()?compose(list[k+1],list[k]):list[k];
  list.resize(j);
 }
 return list.front();
}
R shoot(Spectrum& op,R m,R E,bool entire=false){
 R e=entire?grow(E,E*R("1e-30")):E;
 R u=sq(m),c=m*sqrt(1-sq(e)),d=grow(op.nu(center(c)),10*radius(c))-u;
 check(m>0&&m<3&&e>0&&e<frac(1,5)&&d>frac(1,4)&&d<frac(5,4),"cone range");
 R Y=Z/m,stop=entire?center(512*E):e*7/5;
 Local loc(u,d,Y,e);
 Transfer w=propagate(u,d,e,Y,stop);
 Triple lo=applyTo(w,loc.start(-Z/2)),hi=applyTo(w,loc.start(-2*Z));
 R total;
 int count=entire?384:1;
 for(int i=0;i<count;i++){
  R x=entire?E*(1+R("1e-30")*span(frac(i-192,192),frac(i-191,192))):e;
  R match=x*7/5; Triple h=Local(u,d,x,x).inner(order(),frac(2,5));
  check(Local(u,d,match,x).P>0,"match P");
  Transfer final;
  if(entire){
   // Move onto x-scaled nodes once. On that grid (epsilon/y)^2 is exact.
   Local head(u,d,stop,x);
   Transfer glue;
   for(int j=0;j<3;j++){Triple basis;basis[j]=1;glue[j]=head.series(448*x/stop-1,basis,false,order());}
   final=compose(propagate(u,d,x,448,frac(7,5),true),glue);
  }
  auto det=[&](Triple z){
   if(entire)z=applyTo(final,z);
   return (z[1]*h[0]-z[0]*h[1])/sqrt((sq(z[0])+sq(z[1]))*(sq(h[0])+sq(h[1])));
  };
  R v=span(det(lo),det(hi));
  total=i?span(total,v):v;
 }
 return total;
}
int main(int argc,char** argv){
 try{
 prec=stoi(argv[1]);flint_set_num_threads(1);
 cout<<"FLINT "<<flint_version<<endl;
 Spectrum op(prec==256?53:81);
 global();
 map<string,Phase> lines;
 for(string id:{"0.4","0.5","0.7","1.0","1.2","1.4","1.4366","1.6","1.8","2.0","2.2","2.3","2.4"})lines.emplace(id,Phase(op,id));
 for(string id:{"1.4","1.4366","0.5","1.0","2.0","2.3"}){
  auto& ph=lines.at(id);
  for(int n=10;n<=(id=="2.3"?24:20);n++){
   R E=ph.E(n),width(n>=20?"9e-38":"9.99e-31"),offset=0;
   if(n==10&&(id=="1.4"||id=="1.4366")){
    R out=shoot(op,ph.mu,E,true);
    R ub,lb;arb_get_ubound_arf(arb_midref(ub.a),out.a,prec);arb_get_lbound_arf(arb_midref(lb.a),out.a,prec);cout<<"OUT "<<id<<" 384 "<<lb.str(10)<<" "<<ub.str(10)<<endl;
    check(out<0,"exclusion");
    R step("1e-26"),y=shoot(op,ph.mu,E);
    offset=center(step*y/(y-shoot(op,ph.mu,E*(1+step))));
    width=R("1e-39");
   }
   R a=shoot(op,ph.mu,E*(1+offset-width)),b=shoot(op,ph.mu,E*(1+offset+width));
   cout<<"PAIR "<<id<<" "<<n<<" "<<E.str(43)<<" "<<offset.str(14)<<" "<<width.str(8)<<" "<<a.str(6)<<" "<<b.str(6)<<endl;
   check(a.sign()*b.sign()==-1,"bracket "+id);
  }
 }
 ifstream f("roots.txt");int k,n,cnt=0;string id;
 while(f>>k>>id>>n){
  R e("1e-"+to_string(k)),m(id),dx("2e-13");
  R l=shoot(op,m-dx,e),r=shoot(op,m+dx,e);
  cout<<"MASS "<<k<<" "<<id<<" "<<n<<" "<<l.str(8)<<" "<<r.str(8)<<endl;
  check(l.sign()*r.sign()==-1,"anchor");cnt++;
 }
 check(cnt==27,"anchors");
 R cut=2*pi()/(sq(R("1476.625")/R("1.616255e-35"))-2*pi()),last=1;
 for(int j=-1;j<52;j++){
  R x=j<0?R(".18"):frac(4,5)*lines.at("1.4").E(j);
  R y=shoot(op,R("1.4"),x);
  cout<<"SUN "<<j<<" "<<x.str(20)<<" "<<y.str(7)<<endl;
  check(x>cut&&x<last&&y.sign()==(j%2?-1:1),"solar");last=x;
 }
 cout<<"DONE"<<endl;
 }catch(exception&x){cerr<<"FAIL "<<x.what()<<endl;return 1;}
 flint_cleanup();
}
