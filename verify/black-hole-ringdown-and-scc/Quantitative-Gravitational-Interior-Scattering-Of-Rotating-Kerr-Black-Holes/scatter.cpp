// Unit mass. See the paper for normalization and tail estimates.
#include <grproof/arb_core.hpp>
#include <iostream>
#include <sstream>
using namespace grproof;
using R=Arb;
using C=Acb;
using namespace std;
const C I(0,1);
R maxup(R a,R b){return upper(a)>upper(b)?upper(a):upper(b);}
C conjb(C a){return C(a.re(),-a.im());}
C ex(C x){C z; acb_exp(z.v,x.v,precision);return z;}
R log2b(){R z;arb_const_log2(z.v,precision);return z;}

// Infinite angular operator for spin -2. Reverse LDL, with and without
// a terminal negative rank-two shift to bracket the discarded Schur term.
struct Angular {
    static constexpr int N=260;
    array<R,N> d,e,g;
    Angular(int m,R c) {
        int base=max(m,2);
        auto u=[&](int j){R k=j*j;return sqrt((k-4)*(k-m*m)/(k*(4*k-1)));};
        auto v=[&](int j){return R(2*m)/(j*(j+1));};
        require(c>0 && c<3,"c");
        for (int i=0;i<N;i++){
            int j=base+i;
            R a=u(j),b=u(j+1),z=v(j);
            d[i]=j*(j+1)-2-4*c*z-c*c*(z*z+a*a+b*b);
            e[i]=-4*c*b-c*c*b*(z+v(j+1));
            g[i]=-c*c*b*u(j+2);
        }
    }
    pair<int,R> eval(R x,int shift,bool derive=false) const {
        auto D=d,E=e;
        array<R,N> Dx,Ex;
        D[N-1]=D[N-1]-shift; D[N-2]=D[N-2]-shift;
        int count=0;
        R logder=0;
        for(int i=N-1;i>=0;i--){
            R p=D[i]-x,h=1/p;
            if(p<0)count++;
            R dh;
            if(derive){
                R dp=Dx[i]-1;
                logder=logder+dp*h;
                dh=-h*h*dp;
            }
            if(i==0)break;
            R a=E[i-1];
            D[i-1]=D[i-1]-a*a*h;
            if(derive)Dx[i-1]=Dx[i-1]-2*a*Ex[i-1]*h-a*a*dh;
            if(i==1)continue;
            R b=g[i-2];
            D[i-2]=D[i-2]-b*b*h;
            E[i-2]=E[i-2]-a*b*h;
            if(derive){
                Dx[i-2]=Dx[i-2]-b*b*dh;
                Ex[i-2]=Ex[i-2]-b*(Ex[i-1]*h+a*dh);
            }
        }
        return {count,logder};
    }
    // Independent head-to-tail inertia on a smaller leading block.
    int head(R x, int shift) const {
        constexpr int K=36;
        auto D=d,E=e;
        D[K-2]=D[K-2]-shift; D[K-1]=D[K-1]-shift;
        int n=0;
        for(int i=0;i<K;i++){
            R pivot=D[i]-x;
            require(pivot.disjoint_from_zero(),"head pivot");
            n+=(pivot<0);
            if(i+1<K) D[i+1]=D[i+1]-E[i]*E[i]/pivot;
            if(i+2<K){
                D[i+2]=D[i+2]-g[i]*g[i]/pivot;
                E[i+1]=E[i+1]-g[i]*E[i]/pivot;
            }
        }
        return n;
    }
    R eigen(int index) const {
        R l=-32,h=40;
        for(int k=0;k<36;k++){
            R z=(l+h)/2;
            if(eval(z,0).first<=index)l=z;
            else h=z;
        }
        R z=mid((h+l)/2);
        for(int k=0;k<7;k++){
            auto [cnt,q]=eval(z,0,true);
            R step=1/q;
            z=mid(z-step);
            if(abs(step)<power(R(1)/2,800))break;
        }
        R delta=power(R(1)/2,1300);
        require(eval(z-delta,10).first==index && eval(z+delta,0).first==index+1,
                "infinite angular inertia bracket");
        require(head(z-R("1e-30"),1)==index && head(z+R("1e-30"),0)==index+1,
                "independent angular count");
        return hull(z-delta,z+delta);
    }
};

struct Params {
    R a,d,r,w,c;
    Params(R spin,int m):a(spin),d(2*sqrt(1-a*a)),r(a*a/(1+d/2)),
        w(m*(1+d/2)/(2*a)),c(m*(1+d/2)/2){}
};
// p=z(z-1), b=b0+b1*z+b2*z^2, q=q0+q1*z. z=x at CH, z=1-x at EH.
struct Equation {
    int s;
    C b1,b2,q0,q1,nu;
    Equation(const Params& p,int spin,R lambda,bool eh):s(spin){
        R h=eh?p.r+p.d:p.r;
        R step=eh?-p.d:p.d;
        C iw=I*p.w;
        b1=2*(s+1)+2*iw*(eh?2+p.d:2*p.r);
        b2=2*iw*step;
        q0=(4*s+2)*iw*h-lambda;
        q1=(4*s+2)*iw*step;
        nu=eh?s+4*iw:C(s);
    }
    C F(C j) const{return j*(j-1+b1)+q0;}
    C G(C j) const{return b2*j+q1;}
    // For scaled coefficient vectors (a_n,b_n) of the pure and log parts.
    void check_tail(int N,C rho) const {
        R z=R(1)/N,t=1+(abs(rho)+3)*z,den=1-2*z;
        R f=(t*(t+abs(b1)*z)+abs(q0)*z*z)/2+(abs(b2)*t*z+abs(q1)*z*z)/4;
        R b=f/den;
        R a=(f+z*((2*t+abs(b1)*z)/2+abs(b2)*z/4+(2*t+abs(nu)*z)*b))/den;
        require(N>=400 && a<R(3)/4,"tail induction");
    }
};
struct Jet {C v,d,h;};
C wr(Jet a,Jet b){return a.v*b.d-a.d*b.v;}
// kind 0=EH ingoing, 1=CH smaller exponent with finite part zero,
// 2=CH larger exponent. Local powers use the real log on (0,1).
Jet series(Equation eq,int kind,int N){
    // kind 3: analytic inner outgoing solution away from resonance.
    C rho=kind==0?-eq.nu:C(kind==3?0:(kind==1?min(0,-eq.s):max(0,-eq.s)));
    eq.check_tail(N,rho);
    C a=1,b=0,A=0,B=0,S=1,L=0,U=rho,V=0,h=0;
    for(int n=1;n<N;n++){
        C j=rho+n;
        C f=eq.F(j-1)/2,g=eq.G(j-2)/4;
        C rhs=f*a+g*A+(2*j-3+eq.b1)*b/2+eq.b2*B/4;
        C an,bn;
        if(kind==1 && n==2){
            bn=rhs/(2*j+eq.nu); h=4*bn; an=0;
        }else{
            C den=kind==0?C(n)*j:j*(j+eq.nu);
            bn=(f*b+g*B)/den;
            an=(rhs-(2*j+eq.nu)*bn)/den;
        }
        A=a; a=an; B=b; b=bn;
        S=S+a;L=L+b;U=U+j*a+b;V=V+j*b;
    }
    R err=10*maxup(maxup(abs(a),abs(A)),maxup(abs(b),abs(B)));
    S=inflate(S,err); L=inflate(L,err);
    R de=err*(N+4+abs(rho));
    U=inflate(U,de);V=inflate(V,de);
    R l=-log2b();
    C fac=ex(rho*l);
    return {fac*(S+l*L),(kind==0?-2:2)*fac*(U+l*V),h};
}
struct Result {C T,A,h;};
Result match(Params p,int s,R lambda,int N){
    Equation ch(p,s,lambda,false),eh(p,s,lambda,true);
    Jet E=series(eh,0,N),Z=series(ch,1,N),Y=series(ch,2,N);
    C W=wr(Z,Y);
    require(W.disjoint_from_zero(),"CH basis");
    return {wr(E,Y)/W,wr(Z,E)/W,Z.h};
}
string realbox(R x){
    require(upper(x)-lower(x)<R("1e-52"),"insufficient accuracy");
    return x.canonical(45);
}
string box(C z){return realbox(z.re())+" "+realbox(z.im());}
C product4(C r){return r*(r-1)*(r-2)*(r-3);}
void point(int spin,int l,int m){
    require(spin>=40 && spin<=999 && l>=2 && l<=3 && m>=1 && m<=l,"mode");
    Params p(R(spin)/1000,m);
    R A=Angular(m,p.c).eigen(l-max(m,2));
    R lambda=A+p.c*p.c-2*m*p.c;
    int N=840+static_cast<int>(arf_get_si(arb_midref(p.w.v),ARF_RND_CEIL))*88;
    Result neg=match(p,-2,lambda,N),pos=match(p,2,lambda-4,N);
    C analytic=-((lambda+2+2*I*p.w*p.r)*(lambda+6*I*p.w*p.r)+6*I*p.w*p.d)/2;
    require((analytic-neg.h).contains_zero(),"log obstruction");
    require(abs(2*neg.h)>12*p.w,"angular Starobinsky bound");
    C P=product4(2-4*I*p.w);
    require((P*pos.T+2*neg.h*neg.T).contains_zero(),"TS cross-check");
    for(int s:{-2,2}){
        Result y=s==2?pos:neg;
        require(y.T.disjoint_from_zero() && y.h.disjoint_from_zero(),"resonant zero");
        for(int sign:{1,-1}){
            auto signedbox=[&](C z){return box(sign==1?z:conjb(z));};
            cout<<"MODE "<<spin<<" "<<l<<" "<<sign*m<<" "<<s<<" "<<N<<" "
                <<realbox(lambda-(s==2?4:0))<<" "<<signedbox(y.T)<<" "
                <<signedbox(y.A)<<" "<<signedbox(y.h)<<" "<<realbox(abs(y.T))<<"\n";
        }
    }
}
void statics(){
    Params p(R(1)/2,0);
    for(int l:{2,3})for(int s:{-2,2}){
        Equation q(p,s,l*(l+1)-s*(s+1),false);
        Jet Z=series(q,1,640),Y=series(q,2,640);
        Jet Ze{Z.v,-Z.d,Z.h},Ye{Y.v,-Y.d,Y.h};
        C w=wr(Z,Y);
        int parity=l==2?1:-1;
        C beta=wr(Z,Ze)/w;
        require((wr(Ze,Y)/w+parity).contains_zero() &&
                (wr(Z,Ye)/w-parity).contains_zero() && wr(Ye,Y).contains_zero(),"static parity");
        cout<<"STATIC "<<l<<" "<<s<<" "<<-parity<<" "<<realbox(beta.re())
            <<" 0 "<<parity<<" "<<realbox(Z.h.re())<<"\n";
    }
}

// Positive coefficient majorants on an entire spin interval. Only s=-2.
// Returns bounds for ordinary derivatives through order five at x=1/2.
using Bounds=array<R,6>;
Bounds bound(Equation eq,bool eh,int N){
    C rho=eh?-eq.nu:C(0);
    R r=upper(abs(rho)),v=upper(abs(eq.nu));
    eq.check_tail(N,rho);
    R a=1,b=0,A=0,B=0;
    R b1=upper(abs(eq.b1)),b2=upper(abs(eq.b2)),q0=upper(abs(eq.q0)),q1=upper(abs(eq.q1));
    Bounds z{};
    auto add=[&](int n,R size){
        R h=1;
        for(int k=0;k<6;k++){
            z[k]=upper(z[k]+h*size);
            h=upper(h*2*(r+n+k+1));
        }
    };
    add(0,1);
    for(int n=1;n<N;n++){
        R j=r+n;
        R f=((j+1)*(j+2+b1)+q0)/2,g=(b2*(j+2)+q1)/4;
        R rhs=f*a+g*A+(2*j+3+b1)*b/2+b2*B/4;
        R an,bn;
        if(!eh && n==2){
            bn=rhs/2; an=0;
        }else{
            R den=eh?n*sqrt(R((n-2)*(n-2))+power(eq.nu.im(),2)):R(n*std::abs(n-2));
            bn=(f*b+g*B)/den;
            an=(rhs+(2*j+v)*bn)/den;
        }
        A=a;a=upper(an);B=b;b=upper(bn);
        add(n,a+b);
    }
    add(N+2,20*maxup(maxup(a,A),maxup(b,B)));
    return z;
}
// Axisymmetric, small but nonzero frequency. Match traveling bases directly.
// Compare with the analytic limit only after solving both spin equations.
void nearzero(int a,int l){
    require(a>=1 && a<=999 && (l==2 || l==3),"m=0 point");
    Params p(R(a)/1000,0);
    p.w=R("1e-54"); p.c=p.a*p.w;
    R lam=Angular(0,p.c).eigen(l-2)+p.c*p.c;
    for(int s:{-2,2}){
        R h=lam-(s==2?4:0);
        Equation eh(p,s,h,true),ch(p,s,h,false);
        eh.nu=s+4*I*p.w*(p.r+p.d)/p.d;
        ch.nu=s-4*I*p.w*p.r/p.d;
        Jet E=series(eh,0,1800),O=series(ch,3,1800),T=series(ch,0,1800);
        T.d=-T.d; // kind 0 uses event orientation, here z=x
        C val=wr(O,E)/wr(O,T),refl=wr(E,T)/wr(O,T);
        int e=l==2?1:-1;
        R lim=s==2?R(-e)/(p.r+p.d):R(e)/p.r;
        R err=abs(val-lim);
        require(err<R("1e-40"),"m=0 transmission limit test");
        C scaled=s==-2?refl/(I*p.w):refl*I*p.w;
        R pred=s==-2?R(-e)/(l==2?6:30):R(-e)*(l==2?24:120)*p.d*p.d/(16*p.a*p.a);
        require(abs(scaled-pred)<R("1e-40"),"reflection derivative or residue");
        cout<<"AXIS "<<a<<" "<<l<<" "<<s<<" "<<realbox(lim)<<" "<<box(val)
            <<" "<<box(scaled)<<" "<<err.canonical(60)<<"\n";
    }
}
// Output strict 40-significant-digit lower bounds with an explicit scale.
string down40(R x){
    require(x>0,"positive");
    int n=39;
    while(x<1){x=x*10;n++;require(n<10000,"magnitude");}
    require(x>R(9)/10 && x<10,"normalization");
    string z=(x-R("2e-39")).canonical(39);
    return z.substr(1,z.find(',')-1)+"e-"+to_string(n);
}
Params compact(R t,int m){
    Params p(R(1)/2,m);
    p.a=2*t/(1+t*t); p.d=2*(1-t*t)/(1+t*t);
    p.r=2*t*t/(1+t*t); p.w=m/(2*t); p.c=m/(1+t*t);
    return p;
}
void panel(int i){
    require(i>=0 && i<32,"panel");
    Precision bits(256);
    // Closed cells in t=|a|/r_+. The first cell uses the scaled global
    // estimate. The last includes d=0 only as a coefficient limit.
    R lo=R(i)/32,hi=R(i+1)/32;
    R amin=1/(1+hi*hi); // |a|^2 |T_-| / 2
    R aplus=(1+lo*lo)/2;
    cout<<"TAIL "<<i<<" "<<down40(amin)
        <<" "<<down40(aplus)<<"\n";
    for(int m=1;m<=3;m++){
        if(i==0){
            // W=1+|omega|. Check the uniform derivative & current budget
            // from the paper at 1/W in [0,1] via monomial dominance.
            R g0=32*power(R(1024),260);
            R e=power(R(10),30)*g0, z=power(R(10),32);
            R B=18*(2*e*z+z*z);
            R n=2*m;
            R J=n*(4+n*n)*(1+n*n);
            require(e<R("1e820") && B<R("1e855"),"scaled current");
            R y=J/B;
            // P <= 4 sqrt(20) 17 W^4 and 12 w >= 4W
            cout<<"EDGE "<<m<<" "<<down40(y)<<" "<<down40(y/(sqrt(R(20))*17))<<"\n";
            continue;
        }
        Params L=compact(lo,m),H=compact(hi,m),p=L;
        p.r=hull(L.r,H.r);p.w=hull(H.w,L.w);
        p.c=hull(H.c,L.c);p.d=hull(H.d,L.d);
        R w=upper(p.w),lam=hull(R(-60),R(60));
        Bounds E=bound(Equation(p,-2,lam,true),true,7200);
        Bounds Z=bound(Equation(p,-2,lam,false),false,7200);
        auto B=[&](const Bounds& f,const Bounds& g){
            return (f[0]*(g[5]+16*w*g[4])+f[1]*g[4])/4;
        };
        R u=lower(4*p.w);
        R j=u*(4+u*u)*(1+u*u);
        R t=lower(j/(B(E,Z)+B(Z,E)+B(Z,Z)));
        require(t<1,"current");
        R tp=t*12*lower(p.w)/(4*w*sqrt(4+16*w*w)*(1+16*w*w));
        cout<<"CELL "<<i<<" "<<m<<" "<<down40(t)<<" "<<down40(tp)<<"\n";
    }
}
// Regular scaled limit t -> 1. Compare two-end matching with Gauss summation.
C gamma_ball(C z){
    C g;acb_gamma(g.v,z.v,precision);require(g.finite(),"Gamma");return g;
}
void limit_mode(int l,int m){
    require(l>=2 && l<=3 && m>=1 && m<=l,"limit mode");
    Params p=compact(R(1),m);
    R lam=Angular(m,p.c).eigen(l-max(m,2))+p.c*p.c-2*m*p.c;
    Result neg=match(p,-2,lam,1600),pos=match(p,2,lam-4,1600);
    R disc=9+4*lam-4*m*m;
    C root=disc>0?C(sqrt(disc)):I*sqrt(-disc);
    C c=3-2*I*m;
    C A=(1-2*I*m+root)/2,B=(1-2*I*m-root)/2;
    C T=gamma_ball(c)/(gamma_ball(c-A)*gamma_ball(c-B));
    C U=-2*neg.h*T/product4(2-2*I*m);
    require(abs(T-neg.T)<R("1e-80") && abs(U-pos.T)<R("1e-80"),"Gauss limit");
    require(T.disjoint_from_zero() && U.disjoint_from_zero(),"limit nonvanishing");
    cout<<"LIMIT "<<l<<" "<<m<<" "<<realbox(lam)<<" "<<box(T)<<" "<<box(U)
        <<" "<<realbox(abs(T))<<" "<<realbox(abs(U))<<"\n";
}
int main(int argc,char**argv){
    try {
        Precision bits(1856);
        if(argc==2 && string(argv[1])=="static")statics();
        else if(argc==3 && string(argv[1])=="panel")panel(stoi(argv[2]));
        else if(argc==4 && string(argv[1])=="axis")nearzero(stoi(argv[2]),stoi(argv[3]));
        else if(argc==4 && string(argv[1])=="limit")limit_mode(stoi(argv[2]),stoi(argv[3]));
        else if(argc==4)point(stoi(argv[1]),stoi(argv[2]),stoi(argv[3]));
        else throw runtime_error("static | panel i | axis a l | limit l m | a l m");
        flint_cleanup_master();
        return 0;
    } catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
