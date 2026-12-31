// Scale by L. W=w/L, u=1/L, E=eigenvalue/L^2. Keep c=a0*w fixed.
B a0(){return decimal("0.949211779505");}
B d0(){return sqrt(1-sqr(a0()));}
B pad(B v,B e){return inflate(v,e);}
C Iunit(){return C(0,1);}
B Z0(B W){return W*d0()/2;}
struct PairBound { B logM,pos,X; };
PairBound upperM(B W,B u,int m,B E,int n,bool tinyonly=false){
 B a=a0(),d=d0(),sig=(2*W-m*a*u)/d,X=PI()*(sig+2*W);
 // disk |a-a0|<=0.0004
 B y=decimal(".0046"),T=5,z=Z0(W),realZ=pad(z,z*y);
 C iw=Iunit(),w=inflate(C(W),decimal(".00043")*W);
 C sg=inflate(C(sig),(decimal(".005")*bound(sig)+decimal(".003")*(W+u)));
 C sqA=inflate(C(sqr(a)),decimal(".00077"));
 B val=PI()*upper(sg.real())-2*lower(realZ),pos=10000;
 B frames[2]; B dx=T/n;
 B endZ=realZ*exp(T);
 for(int col=0;col<2;col++){
  int s=col?-2:2;
  C j=col?-iw:iw;
  C base=E+sqr(u)/4+(sqA-8)*sqr(w),L=s*u-2*j*w;
  C B0=4*sqr(w)+sqr(sg)-15*sqr(u)/4-4*s*j*u*w;
  C B1=2*s*u*sg+4*j*w*sg;
  auto potential=[&](B x,int mode){
    // 0..5, or infinite end.
    bool end=mode==2,first=mode==1;
    B g=exp(-x),S=2*g/(1+sqr(g)),H=(1-sqr(g))/(1+sqr(g));
    B z1=realZ/g,h=realZ*g;
    if(end){S=hull(0,S);H=hull(H,1);h=hull(0,h);}
    C S1=inflate(C(S),y*S),H1=inflate(C(H),y*sqr(S));
    C J=inflate(C(h),2*y*h);
    C Z=first?inflate(C(z1),y*z1):C(z1);
    C R=base+B0*sqr(S1)+B1*S1*H1+2*inflate(C(sqr(z)),2*y*sqr(z))+sqr(J)-2*L*J;
    if(end)return R;
    C P=R+sqr(Z)+2*L*Z;
    if(first)P=inflate(P,decimal(".0094")*bound(P)+decimal(".018")*sqr(u));
    return P;
  };
  C R=potential(T,2);
  B minL=lower(L.real());
  if(tinyonly)pos=small(pos,lower(R.real()-sqr(small(0,minL))));
  else {require(endZ+minL>0);
  pos=small(pos,lower(endZ*(endZ+2*minL)+R.real()));
  // k=Z for x>=5. sqrt(1+x)<=1+x/2
  val=val+(sqr(u)/8+norm(L)/2+bound(R)/2)/endZ;
  }
  B rate;
  auto frame=[&](C p){return realball(sqrt(max(0.005,hypot(p.real().guess(),p.imag().guess())+sqr(u).guess())));};
  B A=frame(potential(0,1));frames[col]=A;
  for(int i=0;i<n;i++){
   bool first=5*i<2*n;
   B x=dx*hull(i,i+1);
   C P=potential(x,first);
   pos=small(pos,lower(P.real()));
   B D=frame(potential(dx*(i+1),first));
   B H=hull(A,D);
   rate=rate+upper(sqrt(upper(sqr(u*(D-A)/dx)+norm(P+sqr(H))))/(2*H));
   A=D;
  }
  if(!tinyonly)val=val+rate*dx-(exp(T)-1)*realZ-T*L.real()+bound(log(A/endZ))/2;
 }
 val=val+bound(log(frames[0]/frames[1]))/2;
 require(arb_is_finite(val.x)&&arb_is_finite(pos.x));
 return {upper(val),lower(pos),X};
}
struct Box {
 int m,l;
 B a,b,c,d; // scaled: u in [a,b], E in [c,d], or l>0 fixed and w real in [a,b].
 bool high,top;
};
atomic<int> passed{0},failed{0},calls{0},positive{0},upperpass{0};mutex lockguard;
void cover(Box b,int depth){
 int m=b.m,l=b.l;
 B W=l?hull(b.a,b.b):B(1),u=l?B(1):hull(b.a,b.b),E;
 if(l){
  B mid=(b.a+b.b)/2;
  E=inflate(angular(2,m,l,a0()*mid,false,16).E,(b.b-b.a)*(2+W));
 }else E=hull(b.c,b.d);
 bool force=b.top||(l&&m>0&&l>2&&!(b.a>decimal(".799")));
 bool shortcase=l&&m>0&&l==2&&b.b<decimal(".801");
 int n=(depth>9?200:100);
 auto r=upperM(W,u,m,E,n);
 calls++;
 B margin=lower((shortcase?B(0):2*r.X)+(b.high?B(-1)/10:8*u)-r.logM);
 if((r.pos>0)||(!force&&margin>0)){
  if(r.pos>0)positive++;else upperpass++;
  passed++;
  return;
 }
 if(depth>=15||failed>15){
  lock_guard<mutex> lk(lockguard);
  if(failed++<16)cout<<"FAIL m="<<m<<" l="<<l<<" arg="<<W.str(9)<<" u="<<u.str(8)<<" e="<<E.str(8)<<" pos="<<r.pos.str(6)<<" margin="<<margin.str(6)<<" top="<<b.top<<endl;
  return;
 }
 Box a=b;
 if(l||b.top||(b.b-b.a)*28>b.d-b.c){
  a.b=b.a=(b.a+b.b)/2;
 }else a.d=b.c=(b.c+b.d)/2;
 cover(a,depth+1);
 cover(b,depth+1);
}
void bands(int job,int threads){
 passed=0;failed=0;calls=0;positive=0;upperpass=0;
 vector<Box> boxes;
 for(int m:{2,-2}){
  if(job==1)for(int l=2;l<=6;l++)for(int i=5;i<32;i++)
   boxes.push_back({m,l,B(i)/20,B(i+1)/20,0,0,false,l==6});
  if(job==2||job==3){
   bool high=job==3;
   B a=high?B(0):B(1)/12,b=high?B(1)/12:B(5)/8;
   int n=high?3:12;
   for(int i=0;i<n;i++){
     B l=a+(b-a)*i/n,r=a+(b-a)*(i+1)/n;
     boxes.push_back({m,0,l,r,32,32,high,true});
     for(int j=-2;j<32;j+=2)boxes.push_back({m,0,l,r,j,j+2,high,false});
   }
  }
 }
 atomic<int> idx{0};vector<thread> team;
 for(int j=0;j<threads;j++)team.emplace_back([&]{
  for(int i;(i=idx++)<(int)boxes.size()&&failed<16;)cover(boxes[i],0);
  flint_cleanup();
 });
 for(auto&t:team)t.join();
 cout<<"BAND "<<job<<" positive "<<positive<<" amplitude "<<upperpass<<" boxes "<<boxes.size()<<" checked "<<calls<<" accepted "<<passed<<" errors "<<failed<<endl;
 require(!failed&&calls==passed*2-int(boxes.size())&&positive+upperpass==passed);
}
void alowerpol(ApproxA&A,B mid,B r,int depth,B&minD){
 B loss=r*A.derivbound(r),L=lower(mag(A.eval(mid))),err=A.error;
 B W=A.c.w+A.c.r*hull(mid-r,mid+r);
 Kerr k=A.c.k;
 B K=2*k.t*W-2*k.a,D=4*sqr(k.d),z=2*PI()*K/k.d;
 B h=lower(2*PI()/k.d/(1+large(0,-lower(z))));
 B val=lower(4*h*sqr(large(0,L-loss-err))/((D+4*sqr(K))*(D+sqr(K))*powi(W,5)));
 if(L>loss+err&&val>1){minD=small(val,minD);return;}
 if(depth>20){cerr<<"BAD A "<<W.str(9)<<" "<<val.str()<<endl;require(false);}
 alowerpol(A,mid-r/2,r/2,depth+1,minD);
 alowerpol(A,mid+r/2,r/2,depth+1,minD);
}
void alower(){
 Kerr k=spin(a0());B mini=10000;
 for(int i=10;i<32;i++){
   Cell c(k,2,2,B(2*i+1)/80,B(1)/80);
   require(c.ok(true));c.bounds(true);
   Budget z;ApproxA A(c,z);
   alowerpol(A,0,1,0,mini);
 }
 cout<<"DEN "<<mini.str(8)<<endl;
}
void tinycheck(){
 B mn=10000;
 for(int m:{2,-2})for(int i=0;i<50;i++){
   B W=hull(B(i)/200,B(i+1)/200);
   auto E=angular(2,m,2,a0()*B(2*i+1)/400,false,12).E;
   E=inflate(E,(2+W)/200);
   auto z=upperM(W,1,m,E,200,true);
   mn=small(mn,z.pos);
   if(!(z.pos>0))cerr<<"small "<<m<<" "<<i<<" "<<z.pos.str(6)<<endl;
 }
 cout<<"SMALL "<<mn.str(8)<<endl;
 require(mn>0);
}
// trace bound at a0. add large margin for spin variation using the physical independent c.
void tracecheck(){
 B d=d0(),a=a0();
 for(int m:{2,-2})for(int high:{0,1}){
  B best=-10000;
  int N=high?100:2400;
  for(int j=0;j<N;j++){
   B h=hull(j,j+1)/N,u=high?h/12:B(1),w=high?B(1):12*h;
   B s=(2*w-m*a*u)/d,X=PI()*(s+2*w),Y=PI()*(s-2*w);
   B b=7*sqr(w)-sqr(u)/4-6*sqr(u)+4*a*w*u+sqr(a*w);
   B low=10000;
   for(int k:{2,3,4,5,6,8,12,16}){
     B H=k;
     B e=4*d*w*sqrt(upper(sqr(w)+sqr(u)))*H+sqr(w*d)*(sqr(H)-B(1)/2)+
       (sqr(s)+4*sqr(w)+17*sqr(u)/4)/sqrt(sqr(H)-1);
     B A=realball(sqrt(max(0.1,max(-b.guess(),b.guess()+e.guess()))));
     B G=PI()/A*(bound(sqr(A)+b)+e+decimal(".01"));
     if(A>B(1)/2)low=small(low,upper(G-X-absolute(Y)));
   }
   best=large(low,best);
  }
  cout<<"TRACE "<<m<<" "<<high<<" "<<best.str(7)<<endl;
  require(high?best<-5:best<20);
 }
}

int main(int argc,char**argv){
 flint_set_num_threads(1);
 int threads=atoi(argv[1]);require(threads>=1&&threads<=7);
 cout<<"FLINT "<<flint_version<<" workers="<<threads<<endl;
 for(int p:{256,512}){
  bits=p;
  cout<<"BEGIN_GUARD "<<bits<<endl;
  for(int j:{1,2,3})bands(j,threads);
  tinycheck();alower();tracecheck();
  cout<<"PASS_GUARD "<<bits<<endl;
 }
 flint_cleanup_master();
}
