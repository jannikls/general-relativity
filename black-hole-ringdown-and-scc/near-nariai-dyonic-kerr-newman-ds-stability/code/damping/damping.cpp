// FLINT 3 (Arb). The south-pole derivative test uses an interval
// method. All input boxes and every geometric bound are computed here.
#include <flint/arb.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
using std::string;

static slong prec=512;
static void check(bool b, const string& msg) {
    if (!b) throw std::runtime_error(msg);
}
struct R {
    arb_t v;
    R(long x=0) {arb_init(v); arb_set_si(v,x);}
    R(const R& b):R() {arb_set(v,b.v);}
    R(R&& b) noexcept:R() {arb_swap(v,b.v);}
    R& operator=(R b) noexcept {arb_swap(v,b.v); return *this;}
    ~R(){arb_clear(v);}
    bool finite()const{return arb_is_finite(v);}
    string str()const{
        char *p=arb_get_str(v,13,0);
        string s(p);flint_free(p);return s;
    }
};
R operator+(const R&a,const R&b){R c;arb_add(c.v,a.v,b.v,prec);return c;}
R operator-(const R&a,const R&b){R c;arb_sub(c.v,a.v,b.v,prec);return c;}
R operator-(const R&a){R c;arb_neg(c.v,a.v);return c;}
R operator*(const R&a,const R&b){R c;arb_mul(c.v,a.v,b.v,prec);return c;}
R operator/(const R&a,const R&b){
    check(b.finite() && !arb_contains_zero(b.v),"singular division");
    R c;arb_div(c.v,a.v,b.v,prec);return c;
}
bool operator<(const R&a,const R&b){return a.finite() && b.finite() && arb_lt(a.v,b.v);}
bool operator>(const R&a,const R&b){return b<a;}
R lo(const R&a){check(a.finite(),"lo");R b;arb_get_lbound_arf(arb_midref(b.v),a.v,prec);return b;}
R hi(const R&a){check(a.finite(),"hi");R b;arb_get_ubound_arf(arb_midref(b.v),a.v,prec);return b;}
R mag(const R&a){R c;arb_abs(c.v,a.v);return hi(c);}
R hull(const R&a,const R&b){R c;arb_union(c.v,a.v,b.v,prec);return c;}
R root(const R&a){R c;arb_sqrt(c.v,a.v,prec);check(c.finite(),"square root");return c;}
R rat(long n,long d=1000){return R(n)/d;}
R ten(int e){R c=1;for(int i=0;i<e;i++) c=c*10;return c;}
template<class T> T sq(const T& a){return a*a;}
void grow(R& a,const R& b){if(hi(b)>a) a=hi(b);}
void shrink(R& a,const R& b){if(lo(b)<a) a=lo(b);}
void lt(const string& tag,const R&a,const R&b){
    check(a<b,tag+" failed: "+a.str()+" < "+b.str());
}
void show(const string& label,const R&x){std::cout<<label<<" "<<x.str()<<"\n";}
struct Range {
    R l,r;
    R ball()const{return hull(l,r);}
    R mid()const{return (l+r)/2;}
    Range part(int i,int n)const{return {l+(r-l)*i/n,l+(r-l)*(i+1)/n};}
};
// Exactly four input intervals. The sphere coordinate is introduced below.
const Range X{rat(210),rat(220)}, A{rat(200),rat(210)}, D{rat(10),rat(30)},Y{rat(-10),rat(1010)};
constexpr int N=400;
const R z=R(1)/65536;
#define EACH(i) for(int i=0;i<4;i++)
struct J {
    R v;
    std::array<R,4> d;
    J(const R& x=0,int j=-1):v(x){if(j>=0)d.at(j)=1;}
    J(int x):v(x){}
};
J operator+(const J& x,const J& y){
    J r(x.v+y.v); EACH(i)r.d[i]=x.d[i]+y.d[i]; return r;
}
J operator-(const J& x,const J& y){
    J r(x.v-y.v); EACH(i)r.d[i]=x.d[i]-y.d[i]; return r;
}
J operator*(const J& x,const J& y){
    J r(x.v*y.v); EACH(i)r.d[i]=x.d[i]*y.v+x.v*y.d[i]; return r;
}
J operator/(const J& x,const J& y){
    J r(x.v/y.v); EACH(i)r.d[i]=(x.d[i]-r.v*y.d[i])/y.v; return r;
}
J root(const J& x){
    J r(root(x.v)); EACH(i)r.d[i]=x.d[i]/(2*r.v); return r;
}
struct Parameters {
    J x,a,d,h,b;
    Parameters(const R& X0,const R& A0,const R& D0):
        x(X0,0),a(A0,1),d(D0,2),h(1/(1+x+sq(x)+(1+d)*(2+x+d)+sq(a))),b(2+x+d){}
    J area(const J& r)const{return sq(r)+sq(a);}
    J K(const J& r)const{return (r-x)*(r+b)*h;}
    J L(const J& r)const{return 1/(r-x)+1/(r+b)-2*r/area(r);}
    J center()const{
        R m=hull(R(0),1);
        for(int i=0;i<12;i++){
            R r=1+d.v*m;
            m=(1+d.v*m*(1-m)*L(r).v)/2;
        }
        J u=m,r=1+d*u;
        J P=(1+d*u*(1-u)*L(r))/2;
        R T=area(r).v;
        R Lp=-1/sq(r.v-x.v)-1/sq(r.v+b.v)+2*(sq(r.v)-sq(a.v))/sq(T);
        R den=1-d.v*((1-2*m)*L(r).v+m*(1-m)*d.v*Lp)/2;
        lt("fixed point derivative",0,den);
        EACH(i)u.d[i]=P.d[i]/den;
        return u;
    }
    J south(const R& Y0,int n,const R& q)const{
        J y(Y0,3),t=center(),r0=1+d*t,r=1+d*y;
        J e2=t*(1-t)*K(r0)/area(r0);
        J rad=h*(sq(r)+2*r*r0+3*sq(r0)+sq(a))+sq(d)*e2-1;
        J j=root(rad/area(r)), Jbar=(y-t)*j;
        J JP=j+d*Jbar*(h*(r+r0)/rad-r/area(r));
        J tau=d*L(r0), beta=1-2*y+tau*y*(1-y);
        J Hs=(4-2*tau*(1-2*y)-sq(tau)*y*(1-y))*area(r)/K(r);
        J Vt=(1+sq(Jbar)*Hs)/(d*(root(e2)-beta*Jbar));
        J out=JP/2+2*(r*d*Jbar-a*root(1+h*sq(a)-sq(d)*e2))/area(r)+n*sq(d*(y-t))*j-J(q)*Vt;
        check(out.v.finite(),"nonfinite south");
        EACH(i)check(out.d[i].finite(),"nonfinite derivative");
        return out;
    }
};
struct Cover {
    const R goal=rat(2721,1000000);
    R dx=-10,da=-10,worst=1;
    int count=0,splits=0;
    void leaf(const Range& d,const Range& y,int level=0){
        auto v=Parameters(X.r,A.r,d.ball()).south(y.ball(),N,z);
        R yd=y.mid();
        if(v.d[3]>0) yd=y.l;
        if(v.d[3]<0) yd=y.r;
        R dd=d.mid();
        if(v.d[2]>0) dd=d.l;
        if(v.d[2]<0) dd=d.r;
        R f=Parameters(X.r,A.r,dd).south(yd,N,z).v;
        if(!(v.d[2]>0 || v.d[2]<0)) f=f+(d.ball()-dd)*v.d[2];
        if(!(v.d[3]>0 || v.d[3]<0)) f=f+(y.ball()-yd)*v.d[3];
        if(goal<f){
            shrink(worst,f);count++;return;
        }
        check(level<18,"unresolved south cell: "+f.str());
        splits++;
        for(int i=0;i<2;i++){
            if(level%2==0)leaf(d.part(i,2),y,level+1);
            else leaf(d,y.part(i,2),level+1);
        }
    }
    void run(){
        const int nd=20,ny=17;
        for(int i=0;i<nd;i++)for(int k=0;k<ny;k++){
            Range d=D.part(i,nd),y=Y.part(k,ny);
            auto v=Parameters(X.ball(),A.ball(),d.ball()).south(y.ball(),N,z);
            grow(dx,v.d[0]); grow(da,v.d[1]);
            leaf(d,y);
        }
        lt("monotone x",dx,0);lt("monotone a",da,0);lt("south",goal,worst);
        check(count==nd*ny+splits,"partition");
        std::cout<<"south leaves "<<count<<" splits "<<splits<<"\n";
        show("dB/dx upper",dx);show("dB/da upper",da);show("B lower",worst);
        Parameters p(X.r,A.r,D.l);
        R yp=rat(1634,10000);
        auto witness=p.south(yp,N,z).v;
        lt("upper witness",witness,rat(2727,1000000));
        show("B witness",witness);
        lt("N=120 at new time weight",p.south(Y.l,120,z).v,0);
        lt("double time weight",p.south(yp,N,2*z).v,0);
        lt("reverse spatial weight",p.south(yp,-N,z).v,0);
        auto old=Parameters(X.r,A.r,rat(1744,100000)).south(Y.l,120,z/256).v;
        lt("old witness +",0,old);lt("old witness cap",old,rat(1099,1000000000));
        show("old prescription witness",old);
    }
};

// Coefficients in units T=delta t_*, y=(r-1)/delta.
// The estimates below enclose the *whole* angular interval independently
// of the tighter angular subdivision used later for tensor derivatives.
struct Geo {
    R x,a,d,b,h,xi,y,u,r0,A0,tau,e2,e,E2,r,Ar,K,w,Dbar,bt,C,rad,j,Jb,Jp,Pb;
    explicit Geo(const R& yy,bool point=false){
        x=point?X.mid():X.ball();a=point?A.mid():A.ball();d=point?D.mid():D.ball();b=2+x+d;h=1/(1+x+sq(x)+(1+d)*b+sq(a));xi=1+h*sq(a);
        Parameters p(x,a,d);
        y=yy;u=p.center().v;r0=1+d*u;A0=sq(r0)+sq(a);tau=d*p.L(r0).v;
        e2=u*(1-u)*p.K(r0).v/A0;e=root(e2);E2=sq(d)*e2;
        r=1+d*y;Ar=sq(r)+sq(a);K=h*(r-x)*(r+b);w=y*(1-y);Dbar=w*K;
        bt=1-2*y+tau*w;C=(4-2*tau*(1-2*y)-sq(tau)*w)/K;
        rad=h*(sq(r)+2*r*r0+3*sq(r0)+sq(a))+E2-1;
        j=root(rad/Ar);Jb=(y-u)*j;Jp=j+d*Jb*(h*(r+r0)/rad-r/Ar);
        lt("time denominator",0,e-bt*Jb);
        Pb=(1+sq(Jb)*C*Ar)/(e-bt*Jb);
    }
};
struct Estimates {
    R time=10,scalar=10,radial=10,ang=100,mix=0,m0=0,m1=0,gap=10,W=0,H=0;
    R E=1,Emax=0;
    void principal(const Geo& g,int face=0){
        const R& a=g.a; const R& r=g.r; const R& Ar=g.Ar;
        R charge=g.x*(1+g.d)*g.b*g.h-sq(a);
        lt("charge",rat(85),charge);lt("charge cap",charge,1);
        lt("critical point",0,g.u);lt("critical point",g.u,1);
        lt("tau",mag(g.tau)*mag(1-2*g.y),2);
        lt("K",0,g.K);lt("rad",0,g.rad);lt("A",0,Ar);
        lt("H concavity",-2*g.K+2*g.d*(1-2*g.y)*g.h*(2*r+2+g.d)+2*sq(g.d)*g.w*g.h,0);
        shrink(E,g.e*g.d);grow(Emax,g.e*g.d);
        R S=hull(0,1),c2=hull(0,1),U=sq(r)+sq(a)*c2,th=1+g.h*sq(a)*c2;
        R G=root(th-g.E2),ch=hull(-1,1),s2=Ar/U,t2k=sq(a)/U;
        R J=g.d*g.Jb, w=(r*J+a*ch*G)/Ar, h1s=g.h*a*sq(a)*ch/(Ar*G);
        R div=g.Jp+2*w-h1s*S,w11=g.Jp-t2k*S*w,w33=(1+t2k*S)*w-h1s*S;
        R wm=root(s2*t2k)*(a*ch*J-r*G)/Ar;
        R vT=s2*g.Pb-t2k*S*g.d*g.d*g.e/th;
        lt("orientation",0,vT);
        R ct=(sq(Ar)*g.C-sq(g.d*a)*S/th)/U;
        lt("timelike",0,ct);lt("div",0,div);lt("P",0,g.Pb);
        R dT=root(2*sq(mag(vT))); // timelike dT
        R dy=root(2*sq(mag(s2*g.Jb))+mag(g.Dbar/U));
        R dchiK=root(2*sq(mag(a*G/U))+hi(th/U));
        R p0=N*mag(sq(g.d)*(g.y-g.u))*dy+z*dT/lo(g.d), p1=N/2*dchiK;
        grow(m0,p0);grow(m1,p1);grow(H,2*(p0+p1));
        shrink(gap,ct/(2*sq(dT)));
        if(face!=0){
            lt("outward sign",0,face*g.Jb);
            lt("exit",0,-g.Dbar/U);
            shrink(gap,-g.Dbar/(2*U*sq(dy)));
        }
        shrink(time,div-2*z*g.Pb/g.d);
        shrink(scalar,div/2-z*g.Pb/g.d);
        shrink(radial,div/2+w11-z*g.Pb/g.d);
        shrink(ang,N/2*a*G/Ar-mag(t2k*w)-3*mag(h1s)/2);
        grow(mix,mag(wm));
        grow(W,mag(s2)*root(sq(mag(w11))+sq(mag(w))+sq(mag(w33))+2*sq(mag(wm))));
    }
    void run(){
        for(int i=0;i<32;i++)principal(Geo(Y.part(i,32).ball()));
        principal(Geo(Y.l),-1);principal(Geo(Y.r),1);
        show("E lower",E);show("E upper",Emax);
        show("scaled time lower",time);show("scaled scalar lower",scalar);
        show("scaled radial lower",radial);show("scaled angular gain",ang);
        show("scaled W13/k cap",mix);show("p constant",m0);show("p k coefficient",m1);
        show("normal gap lower",gap);show("W cap",W);show("log weight cap",H);
        lt("time",rat(250),time);lt("scalar",rat(100),scalar);
        lt("radial",rat(700),radial);lt("polar",30,ang);
        lt("W13",mix,rat(250));lt("p0",m0,1);lt("p1",m1,250);
        R bulk=rat(272,100000);
        lt("time after Young",bulk,time-rat(200));
        lt("radial after Young",bulk,radial-rat(250)-10*sq(z)*(1+sq(R(250))));
        lt("polar after Young",bulk,rat(2721,1000000)-10*sq(z));
        lt("angular remainder",rat(250)+10*sq(250*z),ang);
        lt("boundary unit",z,rat(1,4));lt("face A",rat(400),(1-z)/root(R(2)));
        lt("pure time",rat(1,4),(1-root(R(3))*z)/2);lt("null",root(R(2))*z,1-z);
        lt("face E",rat(12,1000000),gap/4);
        lt("principal Schur time",0,3*sq(2-sq(z))/(2*(1+6*sq(z)))-rat(5,4));
        lt("principal Schur space",0,3/(2*(1+2*sq(z)))-rat(5,4));
        lt("W",W,2);
    }
};

// Ordinary partial derivatives up to order two in the scaled chart.
// Hessian entries store derivatives, not Taylor coefficients.
struct Jet {
    R f;
    std::array<R,4> d;
    std::array<std::array<R,4>,4> h;
    Jet(const R& b=0,int j=-1):f(b){if(j>=0)d.at(j)=1;}
    Jet(int b):f(b){}
};
Jet operator+(const Jet&a,const Jet&b){
    Jet w(a.f+b.f);
    EACH(i){w.d[i]=a.d[i]+b.d[i]; EACH(j)w.h[i][j]=a.h[i][j]+b.h[i][j];}
    return w;
}
Jet operator-(const Jet&a,const Jet&b){
    Jet w(a.f-b.f);
    EACH(i){w.d[i]=a.d[i]-b.d[i]; EACH(j)w.h[i][j]=a.h[i][j]-b.h[i][j];}
    return w;
}
Jet operator*(const Jet&a,const Jet&b){
    Jet w(a.f*b.f);
    EACH(i){w.d[i]=a.f*b.d[i]+a.d[i]*b.f;
        EACH(j)w.h[i][j]=a.h[i][j]*b.f+a.f*b.h[i][j]+a.d[i]*b.d[j]+a.d[j]*b.d[i];}
    return w;
}
Jet operator/(const Jet&a,const Jet&b){
    Jet w(a.f/b.f);
    EACH(i)w.d[i]=(a.d[i]-w.f*b.d[i])/b.f;
    EACH(i)EACH(j)w.h[i][j]=(a.h[i][j]-w.f*b.h[i][j]-w.d[i]*b.d[j]-w.d[j]*b.d[i])/b.f;
    return w;
}
Jet root(const Jet&a){
    Jet w(root(a.f));
    EACH(i)w.d[i]=a.d[i]/(2*w.f);
    EACH(i)EACH(j)w.h[i][j]=(a.h[i][j]-2*w.d[i]*w.d[j])/(2*w.f);
    return w;
}
void zero(const R& t,const string& where){
    check(t.finite() && arb_contains_zero(t.v),where+" inconsistent: "+t.str());
}
struct Tensor {
    R Fmax=0,Rmax=0,DWmax=0;
    void box(const Geo& p,const R& c,bool test=false){
        // Rotation symmetry places the center at (k,0,c), k >= 0.
        // Interval c touches an endpoint. Square roots of a rounded interval
        // extending just below zero use the monotone endpoint rule.
        R sm=1-sq(c);
        R k=hull(lo(sm)>0?root(lo(sm)):R(0),root(hi(sm)));
        Jet y(p.y,1),u(0,2),v(0,3),up[4]={0,0,u,v};
        Jet X=k*(1-(sq(u)+sq(v))/2)+c*u,chi=c*(1-(sq(u)+sq(v))/2)-k*u;
        Jet dX[4]={0,0,c-k*u,0-k*v},dc[4]={0,0,(-k)-c*u,0-c*v};
        R T[4]={1,0,0,0},dy[4]={0,1,0,0},ax[4]={0,0,0,k};
        const R& a=p.a;const R& d=p.d;const R& h=p.h;const R& xi=p.xi;
        Jet r=1+d*y, Ar=sq(r)+sq(a),U=sq(r)+sq(a)*sq(chi),S=1-sq(chi);
        Jet th=1+h*sq(a)*sq(chi),K=h*(r-p.x)*(r+p.b),Dbr=y*(1-y)*K;
        Jet bt=1-2*y+p.tau*y*(1-y),C=(4-2*p.tau*(1-2*y)-sq(p.tau)*y*(1-y))/K;
        Jet B=a*(r+p.r0)*(y-p.u)/p.A0,G=root(th-p.E2);
        Jet tr=h*(sq(r)+2*r*p.r0+3*sq(p.r0)+sq(a))+p.E2-1;
        Jet jb=(y-p.u)*root(tr/Ar),den=p.e-bt*jb;
        Jet Q=(bt+p.e*jb*Ar*C)/den;
        Jet ell[4],L[4],vf[4],g[4][4];
        R ig[4][4],V[4],Bnd[4],Dr[4];
        R A=p.Ar,b=B.f,theta=th.f,alpha=1-sq(a)*S.f/p.A0;
        R U0=U.f,om=a*xi/p.A0,az=xi-a*om*S.f;
        EACH(i){
            ell[i]=X*R(i==3)-v*dX[i];
            L[i]=(1-sq(a)*S/p.A0)*T[i]-d*a*ell[i]/xi;
            vf[i]=-p.e*T[i]+Q*dy[i]-a*G*dc[i]/th;
            Dr[i]=A*T[i]-xi*b*ax[i];
        }
        EACH(i)EACH(j){
            R rij=R(i>=2 && i==j);
            Jet gamma=rij+up[i]*up[j];
            g[i][j]=0-Dbr*L[i]*L[j]/U+bt*(L[i]*dy[j]+L[j]*dy[i])+
              U*C*dy[i]*dy[j]+U*gamma/th+
              sq(a)*(xi-h*Ar)*(th*Ar+xi*U)/(U*th*sq(xi))*ell[i]*ell[j]+
              th*Ar*B/(U*xi)*(ell[i]*T[j]+ell[j]*T[i])+th*S*sq(B)*T[i]*T[j]/U;
            ig[i][j]=(-p.C*Dr[i]*Dr[j]+p.bt*(Dr[i]*dy[j]+Dr[j]*dy[i])+
              p.Dbar*dy[i]*dy[j]+theta*rij+
              (h*sq(a)-a*om)*(az+theta)/theta*ax[i]*ax[j]+
              az*d*a/ theta*(ax[i]*T[j]+T[i]*ax[j])+sq(a*d)*S.f/theta*T[i]*T[j])/U0;
        }
        V[0]=(A*p.Pb-sq(a*d)*S.f*p.e/theta)/U0;V[1]=A*jb.f/U0;
        V[2]=a*k*G.f/U0;
        V[3]=k*xi*(-b*p.Pb-d*a*alpha*p.e/theta)/U0;
        R F=0,W1=0,Rm=0;
        EACH(i){
            R q=-V[i];
            EACH(j)q=q+ig[i][j]*vf[j].f;
            zero(q,"raise v");
            EACH(j){
                R test=-R(i==j);
                EACH(l)test=test+ig[i][l]*g[l][j].f;
                zero(test,"metric inverse");
            }
            Bnd[i]=hi(root(hi(ig[i][i]+2*sq(V[i]))));
        }
        R low[4][4][4],ga[4][4][4],W[4][4],dV[4][4];
        EACH(i)EACH(j)EACH(l)low[i][j][l]=(g[i][l].d[j]+g[i][j].d[l]-g[j][l].d[i])/2;
        auto dlow=[&](int m,int i,int j,int t){
            return (g[m][j].h[i][t]+g[m][i].h[j][t]-g[i][j].h[m][t])/2;
        };
        EACH(i)EACH(j){
            W[i][j]=vf[j].d[i];
            EACH(m){
                W[i][j]=W[i][j]-V[m]*low[m][i][j];
                EACH(l)ga[m][i][j]=ga[m][i][j]+ig[m][l]*low[l][i][j];
            }
            R first=dy[i]*L[j].f-dy[j]*L[i].f;
            R second= -A/xi*(R(i==2 && j==3)-R(i==3 && j==2))+
                     b*(dc[i].f*T[j]-dc[j].f*T[i]);
            F=F+hi((mag(first)+mag(second))/U0)*Bnd[i]*Bnd[j];
        }
        if(test){
            R norm=1,trace=0,hs=0;
            EACH(i){
                norm=norm+V[i]*vf[i].f;
                R grad=0;
                EACH(j){
                    grad=grad+W[i][j]*V[j];
                    trace=trace+ig[i][j]*W[i][j];
                    EACH(l)EACH(t)hs=hs+ig[i][l]*ig[j][t]*W[i][j]*W[l][t];
                }
                zero(grad,"geodesic");
            }
            R w2=(p.r*d*jb.f+a*c*G.f)/U0,s2=A/U0,t2=sq(a)*S.f/U0;
            R w1=s2*p.Jp-t2*w2,w3=s2*w2-h*a*sq(a)*S.f*c/(U0*G.f);
            R mixed2=s2*t2*sq((a*c*d*jb.f-p.r*G.f)/U0);
            zero(norm,"normalization");zero(trace-w1-w2-w3,"W trace");
            zero(hs-sq(w1)-sq(w2)-sq(w3)-2*mixed2,"W norm");
            if(c>0 && c<1)lt("lost mixed entry",0,hs-sq(w1)-sq(w2)-sq(w3));
        }
        EACH(i)EACH(m)EACH(n)
            dV[i][m]=dV[i][m]+ig[m][n]*W[i][n]-ga[m][i][n]*V[n];
        EACH(t)EACH(i)EACH(j){
            R w=vf[j].h[t][i];
            EACH(m)w=w-dV[t][m]*low[m][i][j]-V[m]*dlow(m,i,j,t)-
                  ga[m][t][i]*W[m][j]-ga[m][t][j]*W[i][m];
            W1=W1+mag(w)*Bnd[t]*Bnd[i]*Bnd[j];
        }
        // R_{ijkl}, using antisymmetry within both pairs.
        EACH(i)for(int j=i+1;j<4;j++)EACH(l)for(int t=l+1;t<4;t++){
            R w=dlow(i,t,j,l)-dlow(i,l,j,t);
            EACH(m)w=w-ga[m][i][l]*low[m][t][j]+ga[m][i][t]*low[m][l][j];
            Rm=Rm+4*mag(w)*Bnd[i]*Bnd[j]*Bnd[l]*Bnd[t];
        }
        grow(Fmax,F);grow(Rmax,Rm);grow(DWmax,W1);
    }
    void run(){
        const Range Chi{-1,1};
        for(int i=0;i<32;i++){
            Geo p(Y.part(i,32).ball());
            for(int j=0;j<8;j++)box(p,Chi.part(j,8).ball());
        }
        for(const auto& y:{Y.l,R(0),Y.mid(),R(1),Y.r})
            for(const auto& c:{R(-1),rat(-300),rat(300),R(1)})box(Geo(y,true),c,true);
        show("Maxwell cap",Fmax);show("Riemann cap",Rmax);show("nabla W cap",DWmax);
    }
};

void costs(const Estimates& e,const Tensor& t){
    // Use computed upper expressions, rounding only the final tests.
    const R W=e.W,H=e.H,DW=t.DWmax,Rm=t.Rmax,F=t.Fmax;
    const R c=root(sq(z)+1/sq(z)),G=c*W, DG=c*DW;
    R H1=H+2*G,H0=2*DG+sq(G)+2*Rm/z;
    R A0=root(7+6*sq(z)),DA=root(7+2*sq(z))*W,B0=4*W,DB0=4*DW;
    R xx=A0*H1+2*DA+B0+H*A0/2;
    R xy=B0*H1+A0*H0+A0*(Rm+2*sq(W))+DB0, yy=B0*H0;
    show("H1",H1);show("H0",H0);show("I2_xx",xx);show("I2_xy",xy);show("I2_yy",yy);
    lt("F",F,10);lt("nabla W",DW,332);lt("Riemann",Rm,175);
    lt("B0",B0,8);lt("A norm",A0,3);
    lt("H1",H1,300000);lt("H0",H0,ten(12));
    lt("I2_xx",xx,ten(6));lt("I2_xy",xy,4*ten(12));lt("I2_yy",yy,ten(13));
    R eta=1/ten(8),lambda=ten(16);
    lt("reserve",3,lambda*eta);
    R bx=rat(1,4)-eta*ten(6),by=rat(272,100000)*lambda-ten(12)-eta*ten(13)-3*sq(R(8));
    R bxy=300000+eta*4*ten(12);
    R ox=rat(12,1000000)*eta,oy=rat(200)*lambda,oxy=1+8*eta;
    lt("bulk x",rat(100),bx/2);lt("bulk y",1,by-sq(bxy)/(2*bx));
    lt("outgoing x",5/ten(14),ox/2);lt("outgoing y",1,oy-sq(oxy)/(2*ox));
    show("bulk y residual",by-sq(bxy)/(2*bx));
    show("outgoing y residual",oy-sq(oxy)/(2*ox));
    R delta=5/ten(14),beta=1+9*eta+3*lambda/2,Rstar=ten(30);
    lt("both traces",2*beta/delta,Rstar);lt("source",sq((1+11*eta)/delta),Rstar);
    lt("coupled",2*Rstar+32*sq(F)*(1+sq(lambda))*sq(Rstar),ten(96));
    lt("rate / 1000 fails outgoing Young test",oy/1000,sq(oxy)/(2*ox));
}
int main(){
    try {
        for(int bits:{192,384}){
            prec=bits;
            std::cout<<"precision "<<prec<<"\n";
            Cover{}.run(); Estimates e;e.run();Tensor t;t.run();costs(e,t);
        }
        std::cout<<"DAMPING PASS\n";
        flint_cleanup();
        return 0;
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
