// Use the original ball and polynomial wrappers unchanged.
#define main archived_main
#include "verify.cpp"
#undef main
static FP advanceA(B x,B step,FP init,bool origin,string label,int count){
 const int Nq=26;
 Poly r(x),h(init.h),t(init.t),q(init.q);
 r.set(1,step);
 CF<Poly> c(r);
 auto num=[&](){
   Poly T=3*h+c.J*t,S=2*h+c.K*t+c.L*q;
   return (c.C*t+c.D*q)*T-((4*h-2*r*t)*T-c.A*t+2*c.Bt*r*q)*S;
 };
 auto den=[&](){return 13*r*(r-6)*(3*h+c.J*t)/768;};
 B distance=x-B(18)/13;
 B d0=den()[0];
 B dq=c.D[0]*(3*init.h+c.J[0]*init.t)-
   ((4*init.h-2*x*init.t)*(3*init.h+c.J[0]*init.t)-c.A[0]*init.t+2*c.Bt[0]*x*init.q)*c.L[0]
   -2*c.Bt[0]*x*(2*init.h+c.K[0]*init.t+c.L[0]*init.q);
 for(int i=1;i<=Nq;i++){
   t.set(i,q[i-1]*step/i);
   h.set(i,t[i-1]*step/i);
   if(origin){
     B numer=(num()-den()*(r-Poly(x))*diff(q)*Poly(1/step))[i];
     q.set(i,numer/(i*d0-dq));
   }else{
     B numer=(Poly(step)*num()-den()*(r-Poly(B(18)/13))*diff(q))[i-1];
     q.set(i,numer/(i*distance*d0));
   }
 }
 t.set(Nq+1,q[Nq]*step/(Nq+1));
 h.set(Nq+1,t[Nq]*step/(Nq+1));
 h.set(Nq+2,t[Nq+1]*step/(Nq+2));
 // Scaled residual e = step*num - 13 r (r-6) T (r-a)/768 q_s
 Poly e=Poly(step)*num()-den()*(r-Poly(B(18)/13))*diff(q);
 int shift=origin?Nq+1:Nq;
 for(int i=0;i<shift;i++)check(arb_contains_zero(e[i].a),"DSZ recurrence");
 Poly tail;arb_poly_shift_right(tail.a,e.a,shift);
 B I=hull(0,1),X=r.eval(I);
 CF<B> a(X);
 B factor=13*X*(X-6)/768;
 B H=h.eval(I),T=t.eval(I),Q=q.eval(I);
 B B0=3*H+a.J*T;
 B residual=ab(tail.eval(I)/(factor*B0));
 B err;
 arb_get_abs_ubound_arf(arb_midref(err.a),residual.a,P);
 err=4*err/(origin?ab(step)*Nq:ab(distance)*Nq);
 Q=widen(Q,err);T=widen(T,ab(step)*err);H=widen(H,sq(step)*err);
 B denT=3*H+a.J*T,denS=2*H+a.K*T+a.L*Q;
 B Y=(a.A*T-2*a.Bt*X*Q)/denT;
 B d=4*H-2*X*T-Y;
 B Jh=(0-(4+3*Y/denT)*denS-2*d)/(factor);
 B Jt=(a.C+(2*X+(a.A-Y*a.J)/denT)*denS-a.K*d)/(factor);
 B Jq=(a.D-2*a.Bt*X*denS/denT-a.L*d)/(factor);
 B lip=ab(Jq)+ab(step)*(ab(Jt)+ab(step)*ab(Jh));
 B gap=(origin?B(Nq):Nq*ab(distance/step))-lip;
 if(!(pos(gap*err-residual/ab(step))&&neg(denT)&&neg(denS)&&neg(factor)&&pos(err))){
  fprintf(stderr,"FP failure %s %d\n",label.c_str(),count);
  for(auto b:{X,H,T,Q,err,residual,lip,gap,denT,denS,2*H-X*T}){char*s=arb_get_str(b.a,10,0);fprintf(stderr,"%s\n",s);flint_free(s);}
  check(false,"DSZ enclosure");
 }
 FP z{widen(h.eval(1),sq(step)*err),widen(t.eval(1),ab(step)*err),widen(q.eval(1),err)};
 B trace=2*H-X*T;
 B end=2*z.h-(x+step)*z.t;
 if(mutation=="trace"&&count==1)trace=0-trace;
 check(neg(T),"slope");
 if(count<=120)check(pos(trace),"pre-root");
 else if(count<=144)check(neg(T-X*Q),"trace derivative");
 else check(neg(trace),"post-root");
 if(count%32==0||count==-35||count==250||count==132||count==133){
   string j=label+std::to_string(count);
   out(j+".h",z.h);out(j+".t",z.t);out(j+".trace",end);
 }
 if(count==133){
   check(pos(2*init.h-x*init.t)&&neg(end),"Einstein signs");
   auto sign=[&](B s){
     B f=2*widen(h.eval(s),sq(step)*err)-r.eval(s)*widen(t.eval(s),step*err);
     check(pos(f)||neg(f),"undecided");
     return pos(f);
   };
   B l=0,b=1;
   for(int j=0;j<110;j++){
     B mid=(l+b)/2;
     if(sign(mid))l=mid;else b=mid;
   }
   B S=hull(l,b),rho=r.eval(S);
   B t0=widen(t.eval(S),step*err),q0=widen(q.eval(S),err);
   B pi;arb_const_pi(pi.a,P);
   B mass=(t0/q0-rho)/3;
   B area=0-16*t0,weyl=64*sq(pi)*(1-rho/12);
   B dS=0-192*t0/rho,nariai=0-64*t0/rho;
   if(mutation=="mass")mass=0-mass;
   if(mutation=="charge")weyl=64*sq(pi)*(1+rho/12);
   check(pos(q0)&&neg(mass),"scalar mass");
   check(pos(weyl)&&neg(weyl-64*sq(pi)),"Weyl charge");
   out(label+"rho",rho);out(label+"t",t0);out(label+"qroot",q0);
   out(label+"m2",mass);out(label+"S_unit",area);out(label+"dS_dw_unit",weyl);
   out(label+"S_dS",dS);out(label+"S_Nariai",nariai);
   out(label+"w_zero_unit",(0-area)/weyl);
   out(label+"w_critical",(0-3*t0)/(sq(pi)*rho));
 }
 return z;
}

static void horizons(int i){
 const char* data[][2]={
  {"-0.3753019347994561339901135861767160373306639619672360725029972588","-0.6781511309826103239651032723171190183603888904081348311055133549"},
  {"-0.3689682886004448975619991672625638673635730986967397440990183000","-0.6691303560724690013889819813380080929285682812793821764371479445"},
 };
 B h=dec(data[i][0]),t=dec(data[i][1]);
 arb_add_error_2exp_si(h.a,-184);arb_add_error_2exp_si(t.a,-184);
 B a=B(18)/13;
 CF<B> c(a);
 B T=3*h+c.J*t,R=4*h-2*a*t-c.A*t/T,J=2*c.Bt*a/T,W=2*h+c.K*t;
 B u=0-J*c.L,v=c.D-J*W-R*c.L,w=c.C*t-W*R;
 B q=(0-v-root(sq(v)-4*u*w))/(2*u);
 if(mutation=="sheet")q=(0-v+root(sq(v)-4*u*w))/(2*u);
 check(neg(q)&&neg(W+c.L*q),"sheet");
 string label=i?"S2.":"S1.";
 out(label+"q",q);
 for (int dir:{-1,1}){
   FP y{h,t,q};
   B step=B(dir)/256;
   for(int j=0;j<(dir<0?35:250);j++)
    y=advanceA(a+j*step,step,y,j==0,label,dir*(j+1));
 }
}
int main(int argc,char**argv){
 try{
   check(argc==2||argc==3,"args");
   P=std::atoi(argv[1]);check(P==256||P==512,"precision");
   if(argc==3)mutation=argv[2];
   flint_set_num_threads(1);
   horizons(0);horizons(1);
   flint_cleanup_master();return 0;
 }catch(const std::exception&e){fprintf(stderr,"REJECT %s\n",e.what());flint_cleanup_master();return 42;}
}
