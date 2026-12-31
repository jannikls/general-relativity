#include "ball.hpp"
// Autonomous polynomial vector field. The tape generates normalized Taylor coefficients.
struct Op {char op;int i,j;B c;};
thread_local vector<Op> tape;
struct X{
 int n;
 X():n(-1){}
 X(char op,int i,int j,B c=0):n(tape.size()){tape.push_back({op,i,j,c});}
 X(int c):X('c',0,0,c){}
};
X operator+(X a,X b){return X('+',a.n,b.n);}
X operator-(X a,X b){return X('-',a.n,b.n);}
X operator*(X a,X b){return X('*',a.n,b.n);}
X operator*(int i,X b){return X('s',b.n,0,i);}
X operator/(X b,int i){return X('s',b.n,0,B(1)/i);}
X operator-(X b){return (-1)*b;}
X sq(X b){return b*b;}
#ifdef MODES
enum {A,R,H,SI,CO,V,F,E,BASE,Q=BASE+32,DIM};
#else
enum {A,R,H,P,D=P+3,SI=D+2,CO,V,F,E=F+3,HEAT=E+3,Q,DIM};
#endif
using State=array<B,DIM>;
using RHS=array<X,DIM>;
const int g=60,C=-9;
#ifdef MODES
#include "modes.inc"
#else
thread_local bool dissipating=false;
RHS equations(int w,bool rad){
 tape.clear();RHS y,f;
 for(auto &a:y)a=X('v',0,0);
 X a=y[A],r=y[R],h=y[H],v=y[V],s=y[SI],c=y[CO];
 X p[3]={y[P],y[P+1],y[P+2]},d[3]={y[D],y[D+1],-y[D]-y[D+1]};
 X n[3]={w*p[0],w*p[1],0},l[3],ric[3],stress[3],mag[3],e[3],z[3];
 X curv=-sq(n[0]-n[1])/2, shear=sq(d[0])+sq(d[1])+sq(d[2]);
 ric[0]=(sq(n[0])-sq(n[1]))/2;ric[1]=-ric[0];ric[2]=curv;
 f[A]=a*h;f[R]=-r*h;f[H]=( (rad?X(0):64*sq(a)*(1-c)-sq(v)) -shear-curv)/6-sq(h);
 for(int i=0;i<3;i++){f[P+i]=2*p[i]*d[i];stress[i]=0;}
 if(!rad){
  X J[3],ip[3],source=0;
  for(int i=0;i<3;i++){
   int j=(i+1)%3,k=(i+2)%3;
   z[i]=y[F+i];e[i]=y[E+i];ip[i]=p[j]*p[k];
   mag[i]=(-g)*y[F+j]*y[F+k]-(i==2?X(0):w*(y[F+i]-y[F+1-i]));
   J[i]=p[i]*mag[i];stress[i]=ip[i]*sq(e[i])+J[i]*mag[i];source=source+mag[i]*e[i];
  }
  for(int i=0;i<3;i++){
   int j=(i+1)%3,k=(i+2)%3;
   X force=g*(J[j]*z[k]+J[k]*z[j])+(i==2?X(0):w*(J[i]-J[1-i]));
   f[F+i]=e[i];f[E+i]=2*d[i]*e[i]+p[i]*(force-C*v*mag[i]);
  }
  f[SI]=c*v/4;f[CO]=-s*v/4;
  f[V]=(-2)*h*v-4*sq(a)*s+C*sq(r)*source;

  f[HEAT]=0;
  if(dissipating){
    f[V]=f[V]-a*v;f[HEAT]=a*sq(a*v);
    for(int i=0;i<3;i++){
      f[E+i]=f[E+i]-3*a*e[i];
      f[HEAT]=f[HEAT]+3*a*ip[i]*sq(e[i]);
    }
  }
 }else for(int i=SI;i<Q;i++)f[i]=0;
 X avg=(stress[0]+stress[1]+stress[2])/3;
 for(int i=0;i<2;i++)f[D+i]=(-2)*h*d[i]-ric[i]+curv/3+sq(r)*(avg-stress[i]);
 // integrate -2 Tr(Omega wedge Omega), independently of the CS primitive
 X dd[3]={f[D],f[D+1],-f[D]-f[D+1]},q=0;
 for(int i=0;i<3;i++)l[i]=(n[i]-n[(i+1)%3]-n[(i+2)%3])/2;
 for(int i=0;i<3;i++){
    int j=(i+1)%3,k=(i+2)%3;
    X U=dd[i]+sq(d[i]),W=-n[i]*d[i]-l[k]*d[j]-l[j]*d[k];
    X T=n[i]*d[i]-n[j]*d[j]-n[k]*d[k]+l[i]*d[i],Bmag=-n[i]*l[i]+d[j]*d[k]-l[j]*l[k];
    q=q+U*W-T*Bmag;
 }
 f[Q]=(-8)*q;return f;
}
B grav(const State &y,int w){
 B n=w*y[P],m=w*y[P+1],u=y[D],v=y[D+1];
 return -2*((m+n)*sq(m-n)+m*(2*sq(u)+2*u*v-4*sq(v))+n*(2*sq(v)+2*u*v-4*sq(u)));
}
B density(const State&y,int w){
 B a=y[A],s=sq(a)*sq(y[V])/2+sq(sq(a))*16*(1-y[CO]);
 for(int i=0;i<3;i++){
    int j=(i+1)%3,k=(i+2)%3;
    B mag=-g*y[F+j]*y[F+k]-(i==2?B(0):w*(y[F+i]-y[F+1-i]));
    s=s+(sq(y[E+i])/y[P+i]+sq(mag)*y[P+i])/2;
 }
 return s+y[HEAT];
}
B shearcurv(const State&y,int w){return (sq(y[D])+sq(y[D+1])+sq(y[D]+y[D+1])+sq(w*(y[P]-y[P+1]))/2)/2;}
#endif
struct Taylor{
 int m;RHS f;arb_ptr z;
 Taylor(int w,bool rad,int order):m(order),f(equations(w,rad)),z(_arb_vec_init(tape.size()*(m+1))){}
 ~Taylor(){_arb_vec_clear(z,tape.size()*(m+1));}
 arb_ptr at(int i,int j=0){return z+i*(m+1)+j;}
 void jets(const State& y,int last){
   for(int i=0;i<DIM;i++)arb_set(at(i),y[i].v);
   for(int n=0;n<last;n++){
     for(int i=DIM;i<(int)tape.size();i++){
       auto&t=tape[i];auto u=at(i,n),b=at(t.i,n),c=at(t.j,n);
       switch(t.op){
        case 'c':if(n==0)arb_set(u,t.c.v);break;
        case '+':arb_add(u,b,c,prec);break;
        case '-':arb_sub(u,b,c,prec);break;
        case 's':arb_mul(u,b,t.c.v,prec);break;
        case '*':arb_dot(u,nullptr,0,b-n,1,c,-1,n+1,prec);break;
       }
     }
     for(int i=0;i<DIM;i++)arb_div_ui(at(i,n+1),at(f[i].n,n),n+1,prec);
   }
 }
 bool step(State&y,const B& h,bool validate){
   State tail;
   if(validate){
    State tube=y;B span=hull(0,h);bool good=false;
    for(int it=0;it<18;it++){
     jets(tube,1); good=true;
     for(int i=0;i<DIM;i++){
        B v;arb_mul(v.v,at(i,1),span.v,prec);
        B q=y[i]+v;
        if(!arb_contains_interior(tube[i].v,q.v)){
          tube[i]=hull(tube[i],q);
          mag_mul_ui(arb_radref(tube[i].v),arb_radref(tube[i].v),2);
          arb_add_error_2exp_si(tube[i].v,-prec/2);
          good=false;
        }
     }
     if(good)break;
    }
    if(!good)return false;
    jets(tube,m);
    for(int i=0;i<DIM;i++)arb_set(tail[i].v,at(i,m));
   }
   jets(y,validate?m-1:m);
   for(int i=0;i<DIM;i++){
      B v=tail[i];if(!validate)arb_set(v.v,at(i,m));
      for(int j=m-1;j>=0;j--){arb_mul(v.v,v.v,h.v,prec);arb_add(v.v,v.v,at(i,j),prec);}
      y[i]=validate?v:v.point();
   }
   return true;
 }
 B eps(const State&y){jets(y,1);B b;arb_set(b.v,at(H,1));return 1-b/sq(y[H]);}
};
#ifndef MODES
string run(int w,int bits,int order,int speed,bool validate,const string&seed){
 prec=bits;ostringstream out;
 B x=B("1.05"),h0=sqrt(16*(1-cos(x))/3),q=h0/30,t(seed.c_str());
 State y;y[A]=1;y[R]=1;y[V]=5*h0/C;y[SI]=sin(x);y[CO]=cos(x);
 for(int i=0;i<3;i++){y[P+i]=1;y[F+i]=q+(i==0?t:i==1?-t:B(0));y[E+i]=q*h0;}
 y[H]=sqrt(density(y,w)/3);
 B eta=0,rd,peak=0,maxerr=0,maxham=0;
 bool gradual=getenv("GRADUAL")!=nullptr;
 int steps=0;out<<"gradual="<<gradual<<" "<<"flint="<<flint_version<<" prec="<<bits<<" order="<<order<<" speed="<<speed<<" validated="<<validate<<" w="<<w<<" seed="<<seed<<"\n";
 out<<"eta a epsilon k_over_aH p1_minus_p2 G integral diff Hamiltonian W heat_fraction\n";
 for(int phase=0;phase<3;phase++){
    if(phase==1&&!gradual)continue;
    int ph=(phase==2);dissipating=(phase==1);
    Taylor ode(w,ph,order);
    vector<B> targets;
    if(!gradual&&phase==0)for(auto s:{"0","0.3","0.5","0.6","0.64","0.67","0.675","0.677","0.679"})targets.push_back(B(s));
    else if(phase==0)for(auto s:{"0","0.3","0.5","0.6","0.64","0.67","0.675","0.677"})targets.push_back(B(s));
    else if(phase==1)for(auto s:{"0.679","0.681","0.683","0.685","0.687","0.69","0.695","0.70"})targets.push_back(B(s));
    else{rd=density(y,w);if(!gradual)targets.push_back(B("0.679"));for(auto s:{"0.70","0.73","0.75","0.8","1","1.5"})targets.push_back(B(s));if(!validate)for(auto s:{"3","6","12"})targets.push_back(B(s));}
    for(B end:targets){
     bool more=eta<end;while(more){
       double freq=ph?max(2.*abs(w),y[H].mid()):max({2.*abs(w),y[H].mid(),60.*abs(y[F].mid()),9.*abs(y[V].mid()),y[A].mid()});
       require(isfinite(freq)&&freq<1e5,"bad frequency");
       B step=B(1)/int(ceil(speed*freq));
       bool last=!(eta+step<end); if(last)step=end-eta;
       while(!ode.step(y,step,validate)){step=step/2;last=false;require(step.mid()>1e-11,"tube failure at "+eta.str());}
       eta=last?end:eta+step; steps++;more=!last;
       B gg=grav(y,w),err=abs(gg-y[Q]),ham=abs((3*sq(y[H])-shearcurv(y,w))*sq(y[A])/(ph?rd:density(y,w))-1);
       if(validate){require(err.zero()&&ham.zero(),"constraint at "+eta.str());}
       peak=mx(peak,abs(gg).upper());maxerr=mx(maxerr,err.upper());maxham=mx(maxham,ham.upper());
       if(steps%100==0 && getenv("TRACE"))cerr<<steps<<" "<<eta<<" "<<y[H]<<" "<<gg<<" "<<ham<<"\n";
       require(ham<B("1e-4"),"wide at "+eta.str()+" "+ham.str());
     }
     B gw=g*y[F]*y[F+1]*y[F+2]+w*sq(y[F]-y[F+1])/2;
     if(ph==0 && gradual && end.mid()==0.70)require(B("0.999")<y[HEAT]/density(y,w),"incomplete transfer");
     out<<eta<<" "<<y[A]<<" "<<ode.eps(y)<<" "<<2*abs(w)/y[H]<<" "<<y[P]-y[P+1]<<" "<<grav(y,w)<<" "<<y[Q]<<" "<<y[Q]-grav(y,w)<<" "<<(3*sq(y[H])-shearcurv(y,w))*sq(y[A])/(ph?rd:density(y,w))-1<<" "<<(ph?B(0):gw)<<" "<<(ph?B(1):y[HEAT]/density(y,w))<<"\n";
    }
 }
 if(validate){
   B u=log(y[P]*y[P+1])/4,up=(y[D]+y[D+1])/2;
   B J=sq(y[A])*shearcurv(y,w),h=y[H],delta=h/(2*abs(w)*exp(2*u));
   B temp=sqrt(sqrt(30*rd*B("1e10")/(sq(pi())*B("106.75"))));
   B aS=B("2.435323e13")*temp/B("131.7"),entropy=2*sq(pi())*B("106.75")*cube(temp)/45;
   B kap=B(28)/79*3/(384*sq(pi())),Y=kap*544*J/(sq(aS)*entropy);
   require(abs(u)<B(".001")&&abs(up/h)<B(".001")&&delta<B(".078")&&J/rd<B("1e-6")&&B(0)<J&&B(0)<rd&&B(0)<h&&abs(w)==8&&y[A]<aS,"bootstrap");
   out<<"u "<<u<<" up_over_H "<<up/h<<" delta "<<delta<<" J "<<J<<" rho_comoving "<<rd<<" a_sph "<<aS<<" entropy "<<entropy<<" Y_bound "<<Y<<" eta_bound "<<Y*B("7.04")<<"\n";
 }
 out<<"steps "<<steps<<" max_abs_sampled_G "<<peak<<" max_abs_defect "<<maxerr<<" max_rel_Hamiltonian "<<maxham<<" last_over_peak "<<abs(grav(y,w))/peak<<"\n";
 require(maxerr<B("1e-14")&&maxham<B("1e-10")&&abs(grav(y,w))<peak/50,"accuracy or decay");
 out<<"PASS\n";return out.str();
}
int main(int argc,char**argv){
 require(argc>=7,"bits order speed validate seed w [0=both]");
 int bits=atoi(argv[1]),m=atoi(argv[2]),speed=atoi(argv[3]),cert=atoi(argv[4]),w=atoi(argv[6]);
 if(w)cout<<run(w,bits,m,speed,cert,argv[5]);
 else{string a,b;thread t([&](){a=run(-8,bits,m,speed,cert,argv[5]);});thread u([&](){b=run(8,bits,m,speed,cert,argv[5]);});t.join();u.join();cout<<a<<b;}
}


#endif
