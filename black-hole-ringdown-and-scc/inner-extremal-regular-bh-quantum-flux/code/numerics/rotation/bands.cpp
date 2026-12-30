// Independent calculation. Standalone FLINT ball checks. No target code, tables, or headers.
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/flint.h>
#include <array>
#include <iostream>
#include <string>
#include <stdexcept>
using namespace std;
static slong bits;
static void demand(bool b,const string& s){if(!b)throw runtime_error(s);}
struct B{
    arb_t t;
    B(long a=0){ arb_init(t);arb_set_si(t,a); }
    B(const B& x){arb_init(t);arb_set(t,x.t);}
    B& operator=(const B& x){arb_set(t,x.t);return *this;}
    ~B(){arb_clear(t);}
};
#define BIN(o,f) B operator o(const B&x,const B&y){B z;f(z.t,x.t,y.t,bits);return z;}
BIN(+,arb_add)
BIN(-,arb_sub)
BIN(*,arb_mul)
BIN(/,arb_div)
#define UN(f,h) B f(B x){h(x.t,x.t,bits);return x;}
UN(root,arb_sqrt)
UN(ball_log,arb_log)
UN(ex,arb_exp)
UN(sqr,arb_sqr)
UN(em1,arb_expm1)
UN(ei,arb_hypgeom_ei)
UN(erfi,arb_hypgeom_erfi)
B pi(){B x;arb_const_pi(x.t,bits);return x;}
B pow2(long e){B x=1;arb_mul_2exp_si(x.t,x.t,e);return x;}
bool operator<(const B& x,const B& y){return arb_lt(x.t,y.t);}
void zero(const B& x,string key,int loss=75){
    demand(arb_contains_zero(x.t)&&arb_lt((0-x).t,pow2(loss-bits).t)&&x<pow2(loss-bits),key);
}
void emit(string key,B x){
    demand(arb_is_finite(x.t)&&arb_rel_accuracy_bits(x.t)>bits-48,key);
    fmpz_t l,u,e;fmpz_init(l);fmpz_init(u);fmpz_init(e);
    arb_get_interval_fmpz_2exp(l,u,e,x.t);
    cout<<key<<" "; fmpz_print(l);cout<<" ";fmpz_print(u);cout<<" ";fmpz_print(e);cout<<"\n";
    fmpz_clear(l);fmpz_clear(u);fmpz_clear(e);
}
// In the entire m=0 patch, diagonal spatial form in r, z=cos(theta), phi.
// All-lower Riemann from first and second metric derivatives, then K.
void core(B a,B r,B z){
    B A=sqr(r)+sqr(a), S=sqr(r)+sqr(a*z), w=1-sqr(z);
    demand(0<S && 0<w && r<a/(8*(1+a)),"oblate patch");
    B g[3]={S/A,S/w,A*w}, d[3][3], dd[3][3][3];
    d[0][0]=2*r*sqr(a)*w/sqr(A); d[0][1]=2*sqr(a)*z/A;
    d[1][0]=2*r/w; d[1][1]=2*z*A/sqr(w);
    d[2][0]=2*r*w; d[2][1]=-2*A*z;
    dd[0][0][0]=2*sqr(a)*w*(A-4*sqr(r))/(sqr(A)*A);
    dd[0][0][1]=dd[0][1][0]=-4*r*sqr(a)*z/sqr(A);
    dd[0][1][1]=2*sqr(a)/A;
    dd[1][0][0]=2/w;dd[1][0][1]=dd[1][1][0]=4*r*z/sqr(w);
    dd[1][1][1]=2*A*(w+4*sqr(z))/(w*sqr(w));
    dd[2][0][0]=2*w;dd[2][0][1]=dd[2][1][0]=-4*r*z;dd[2][1][1]=-2*A;
    auto G=[&](int h,int i,int j){return ((h==i?d[h][j]:B())+(h==j?d[h][i]:B())-(i==j?d[i][h]:B()))/2;};
    auto D=[&](int i,int j,int k,int l){return i==j?dd[i][k][l]:B();};
    B K=0;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)for(int l=0;l<3;l++){
        B R=(D(i,l,j,k)+D(j,k,i,l)-D(i,k,j,l)-D(j,l,i,k))/2;
        for(int h=0;h<3;h++)R=R+(G(h,i,l)*G(h,j,k)-G(h,i,k)*G(h,j,l))/g[h];
        zero(R,"core Riemann");
        K=K+sqr(R)/(g[i]*g[j]*g[k]*g[l]);
    }
    zero(K,"core K");
}
// Truncated series about r=1, directly from P and the rational denominator.
using Jet=array<B,5>;
Jet mul(const Jet& x,const Jet& y){
    Jet r{};
    for(int i=0;i<5;i++)for(int j=0;j<=i;j++)r[i]=r[i]+x[j]*y[i-j];
    return r;
}
B cubic(B a,int beta){
    Jet r={1,1}, A=mul(r,r), P={0,0,0,-3,1}, den=mul(A,Jet{8+beta,8});
    A[0]=A[0]+sqr(a);
    Jet D=mul(A,P);
    for(int i=0;i<5;i++){
        den[i]=den[i]+P[i];
        for(int j=0;j<i;j++)D[i]=D[i]-D[j]*den[i-j];
        D[i]=D[i]/den[0];
    }
    for(int j=0;j<3;j++)demand(arb_is_zero(D[j].t),"vanishing jet");
    zero(D[3]*(8+beta)+3*A[0],"delta3");
    demand(D[3]<0 && 0<D[4],"multiplicity");
    return D[3];
}
void metric(B a,B b){
    B rho=a/(8*(1+a));
    core(a,0,B(3)/7);core(a,rho/2,0);core(a,rho/8,B(1)/32);
    for(B r:{b+1,b-B(1)/4,B(11)/8})for(B t:{B(0),B(2)/5,B(1)}){
        B A=sqr(r)+sqr(a),S=A-sqr(a)*t;
        B P=sqr(r-1)*(r-1)*(r-4);
        B delta=(2<r)?(r-b)*(r-8+b):A*P/(P+sqr(r)*(8*r+4));
        if(2<r)zero(delta-A+8*r,"exterior/collar");
        B T=(-1*delta+sqr(a)*t)/S, W=a*t*(delta-A)/S, L=t*(sqr(A)-delta*sqr(a)*t)/S;
        zero(T*L-sqr(W)+delta*t,"determinant");
        zero(T*A+W*a+delta,"g_ru");
        zero(W*A+L*a-a*t*delta,"g_rphi");
        zero(T*sqr(A)+2*W*A*a+L*sqr(a)+delta*S,"g_rr");
        if(0<t){
            B omega=B(17)/100,m=-2;
            B form=S*(L*sqr(omega)+2*W*omega*m+T*sqr(m))/(T*L-sqr(W));
            zero(form+sqr(A*omega-a*m)/delta-sqr(m-a*omega*t)/t,"separation");
            B wrong=a/(1+sqr(a));
            demand(0<T+2*W*wrong+L*sqr(wrong)+S*delta/sqr(A),"frozen Omega attack");
        }
    }
}
// Test folded density vs two signed squares and vs oscillator numbers.
// The phases enter only through the cosine of their sum.
void channels(B a,B b,B k){
    B O=a/(8*b),I=a/(1+sqr(a));
    int count=0;
    for(B freq:{O/2,(I+O)/2,2*I,O+pow2(-30),O-pow2(-30),I+pow2(-30),I-pow2(-30)}){
        B p=freq-I,q=freq-O, ap=p<0?0-p:p;
        B x=pi()*q/k,z=ex(0-x),t=0-em1(-2*x),R=q<0?B(5)/4:B(3)/4;
        B A=2+sqr(q/p),D=A-q/p;
        demand(0<D && 0<q*t && 0<(1-R)/q,"signs");
        for(B phase:{B(-1),B(-3)/5,B(0),B(4)/5,B(1)}){
            B y=root(R*A*D)*phase;
            B raw=sqr(p)/q*((1-R)*A+((1+sqr(z))*(R*A+D)+4*z*y)/t);
            B J=(raw-ap)/2;
            B pos=sqr(p)*(D+R*A*sqr(z)+2*z*y)/(q*t);
            B neg=sqr(p)/q*((1-R)*A+(R*A+D*sqr(z)+2*z*y)/t);
            B thermal=(1-R)/em1(2*x);
            B alt=sqr(p)*(A+R*D*sqr(z)+2*z*y)/(q*t)+ap*thermal;
            zero(J-(p<0?neg:pos),"signed",125);
            zero(J-(p<0?alt:pos),"oscillator",125);
            demand(0<J && 0<thermal,"occupation");
            if(p<0)zero(pos-J-ap,"wrong branch overcount",125);
            if(q<0)demand(ap*(R-1)<J,"transmission");
            count++;
        }
    }
    demand(count==35,"channels");
}
// Use two comparison inequalities. Tighter one uses 1+24/(r-b)
// and exact integration of log(r/b) against the constant term.
B mono(string id,B a,B b,B k,B outer2,B inner2,B angularArea,bool tight,bool kerr){
    B w=pow2(tight?-17:-25), R=tight?1800:65536, t=ball_log(R/b);
    B I=(tight?(R*(t-1)+b):3*R*t)+12*t*(t+2), d=2*w*sqr(a)/b;
    B err=root(2)*(4*w*I+d*ex(d));
    B tail=(tight && kerr?8/sqr(R):24/(R*(R-8)))+sqr(a)/(3*R*sqr(R))+4*sqr(w*a)/R;
    B prob=4*ex(2*tail/w)*outer2/sqr(R*(1-err));
    B y=outer2/inner2*ex(2*w*sqr(a));
    B gap=root(1-prob)-ex(2*pi()*w/k)*(y-1)/(y+1);
    demand(err<1 && prob<1 && 0<gap && 8*sqr(w*a)<1,"infrared");
    B floor=3*sqr((1-8*sqr(w*a))*w*gap)/(16*sqr(pi())*angularArea*em1(4*pi()*w/k));
    emit(id+".error",err);emit(id+".trans",root(prob));emit(id+".gap",gap);emit(id+".C0",floor);
    return floor;
}
B superband(string id,B a,B b,bool tight){
    B A=1+sqr(a),O=a/(8*b),I=a/A,d=b-4;
    B lo=O*(tight?9:8)/20,hi=O-lo, M=hi/lo;
    B F2=1-16*b/(4*sqr(b)+sqr(a));
    demand(B(1)/6<F2 && a/(4*sqr(b)+sqr(a))<2*lo && hi<I && hi<O && 2*sqr(a*hi)<1,"band");
    B near=(tight?2*hi/O*b/d:B(6))*b*sqr(O);
    B far=(tight?1/F2:B(6))*hi*a/b;
    B j=near+far+(2+sqr(a*hi))/b+(tight?B(1)/8:1/b)+sqr(a)/(3*sqr(b)*b);
    B ampl=ex((0-j)/lo)/M;
    B C=3*sqr(1-2*sqr(a*hi))*(I-hi)*(hi-lo)*ampl/(16*sqr(pi())*A);
    emit(id+".J",j);emit(id+".amplification",ampl);emit(id+".C1",C);
    return C;
}
// Continuous small collar, including a zero of w_r. Use only a lower
// angular form bound and n^2 >= 2. Independently of the phase threshold,
// bound the geometric contribution to the bracket in P^2.
void collar(B a,int beta){
    B X=pow2(-5),x; arb_union(x.t,B(0).t,X.t,bits);
    B r=1+x,A=sqr(a)+sqr(r),D=sqr(r)*(8*r+beta)-sqr(x)*x*(3-x);
    B Dr=2*r*(8*r+beta)+8*sqr(r)-9*sqr(x)+4*sqr(x)*x;
    B d=(3-x)/D;
    demand(B(1)/6<d && d<B(251)/1000 && 0<Dr && (1+d*Dr)/D<2 && A<15 && 1<A,"inner metric bounds");
    B geom=(r*(3*sqr(X)*d+2*X*sqr(X))+X*sqr(X)*d)/2;
    demand(geom<B(1)/2000,"curvature term");
    B y=pow2(-9),Lmin=root(1-sqr(B(1)/2+y))/(1+sqr(a))-a*y;
    demand(B(1)/20<Lmin && B(1)/50000<d/A*(B(1)/400-geom),"near shift");
    demand(d/A*geom<B(1)/7000 && X*sqr(X)/7000<sqr(y)/2,"away from shift");
    demand(d/A*(sqr(1+a)+geom)<6,"upper frequency");
    // Open-strip zero atom and bounded affine counterexample.
    for(B t:{pow2(-6),pow2(-12)}){
        B R=1+t, area=sqr(R)+sqr(a),P=t*sqr(t)*(t-3);
        B F=P/(P+sqr(R)*(8*R+beta)), delta=area*F;
        B Dh=F/(2*delta);
        zero(sqr(Dh)-1/(4*sqr(area)),"atom");
        zero((sqr(F)/4)*sqr(2/F)-1,"cancellation");
    }
}
void endtests(){
    B X=pow2(-5);
    // I <= a0 + a1 sqrt(I) with P0. If I>=3 divide by I.
    B test=(1+3*X)/3+root(2*root(X))*root(3)/2;
    demand(test<1,"crossing bootstrap");
    emit("cross.ratio",test);
    for(int h:{1,2,4}){
        B k=B(h)/2, shape=2+1/k, integral;
        // Exact weight integral up to x=1 for b=g=1.
        arb_hypgeom_gamma_upper(integral.t,shape.t,B(0).t,0,bits);
        B complete=integral;
        arb_hypgeom_gamma_upper(integral.t,shape.t,B(1).t,0,bits);
        B atOne=integral;
        arb_hypgeom_gamma_upper(integral.t,shape.t,pow2(-1).t,0,bits);
        demand(0<atOne && atOne<integral && integral<complete,"ultraflat weight");
        emit("weight."+to_string(h),ex(ball_log(B(2))*shape)*integral/k);
    }
    for(int n:{1,2,3,7})for(int sign:{-1,1}){
        B y=pow2(-12*n),F=-3*y/16,alpha=B(7)/3,scale=1;
        for(int i=1;i<n;i++)scale=scale*sqr(alpha);
        B component=4*sign/sqr(F),Wn=y*alpha*root(scale);
        zero(sqr(Wn)*component/sqr(alpha)-4*sign*scale/sqr(B(3)/16),"affine weights");
        demand(1<sqr(y)*component*sign && 1<1/(0-F),"growth");
        zero(4*(sqr(F)/4)/sqr(F)-1,"bounded component");
    }
}
void spin(int percent){
    string id="a"+to_string(percent);
    B a=B(percent)/25, d=root((4-a)*(4+a)), b=4+d, k=(b-(8-b))/(16*b);
    B I=1+sqr(a), H=8*b;
    demand(1<2*d/3 && b<8 && 4<b && a<b && 4/d<3 && b/(2*d)<2,"join");
    zero(sqr(b)+sqr(a)-H,"Kerr");
    metric(a,b);channels(a,b,k);
    emit(id+".b",b);emit(id+".kappa",k);emit(id+".OmPlus",a/H);emit(id+".OmMinus",a/I);
    B C=mono(id,a,b,k,H,I,I,false,true),U=superband(id,a,b,false);
    B C2=mono("new."+id,a,b,k,H,I,I,true,true),U2=superband("new."+id,a,b,true);
    demand(C<C2&&U<U2,"improvement");
    for(int beta:{4,8}){
        string s=id+".IE"+to_string(beta);
        collar(a,beta);
        B j=cubic(a,beta), boost=sqr(2*I/j);
        emit(s+".Delta3",j);emit(s+".poleFloor",C*boost);emit(s+".equatorExtra",U*boost);
        emit(s+".rescaled",C*boost*sqr(sqr(B(7)/3)));
        emit("new."+s+".B",C2*boost);emit("new."+s+".U",U2*boost);
    }
}
// Exact antiderivatives after the reciprocal-power substitution, no Taylor cutoff.
B primitive(int h,B t){
    if(h==4)return 2*(root(pi())*erfi(root(t))-ex(t)/root(t));
    B v=ei(t)-ex(t)/t;
    return h==1?(v-ex(t)/sqr(t))/2:v;
}
void flat(int h,int u){
    string s="flat"+to_string(h)+"."+to_string(u);
    B V=h==4?1/root(u):h==2?1/B(u):1/sqr(u);
    B v=4*(primitive(h,u)-primitive(h,1))/h;
    B jac=2*ex(u), scale=sqr(jac), F=0-ex(-u);
    zero(F*jac+2,"dv/dV");
    zero((sqr(F)/4)*scale-1,"bounded control");
    demand(0<v && 0<scale,"flat");
    emit(s+".V",V);emit(s+".v",v);emit(s+".boost",scale);
    emit(s+".V6boost",sqr(V*sqr(V))*scale);emit(s+".asymptoticRatio",v*u*h/(2*V*jac));
}
// Superradiant diagonal channels on the fastest exterior.
// lo <= min(omega, -q), and max(omega, -q) <= m O.
void diagonal(){
    B a=B(18)/5,d=root(16-sqr(a)),b=4+d,O=a/(8*b),I=a/(1+sqr(a));
    B F2=1-16*b/(4*sqr(b)+sqr(a)),O2=a/(4*sqr(b)+sqr(a));
    for(int m=2;m<=20;m++){
        B hi=m*O/2, cap=B(4)/(5*a);
        if(cap<hi)hi=cap;
        B lo=9*hi/10;
        demand(0<lo && lo<hi && hi<m*O-lo && 0<F2 && a*hi<1,"diagonal band");
        B near=2*b*b*sqr(m*O)/d,far=(2*hi+m*O2)*m*a/(2*b*F2);
        B j=near+far+(m*(m+1)+sqr(a*hi))/b+B(1)/8+sqr(a)/(3*sqr(b)*b);
        B gain=lo/(m*O)*ex((0-j)/lo);
        B rate=sqr(1-sqr(a*hi))*(m*I-hi)*(hi-lo)*gain/(8*sqr(pi())*(1+sqr(a)));
        demand(0<rate,"diagonal positivity");
        for(int beta:{4,8})emit("diag."+to_string(m)+".IE"+to_string(beta),4*rate*sqr(B(8+beta)/3));
    }
}
int main(){
    try{
        flint_set_num_threads(1);
        cout<<"FLINT "<<flint_version<<"\n";
        for(bits=256;bits<=512;bits*=2){
            cout<<"BITS "<<bits<<"\n";
            endtests(); diagonal();
            for(int s:{25,50,70,90})spin(s);
            mono("uniform",4,4,B(1)/60,81,1,25,false,false);
            for(int beta:{4,8}){
                B k=B(27)/(32*(32+beta));string s="flatIE"+to_string(beta);
                B old=mono(s,0,4,k,16,1,1,false,false);
                demand(old<mono("new."+s,0,4,k,16,1,1,true,false),"flat improvement");
            }
            for(int h:{1,2,4})for(int u:{4,16,64,256})flat(h,u);
            cout<<"PASS "<<bits<<"\n";
        }
        flint_cleanup();
    }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
