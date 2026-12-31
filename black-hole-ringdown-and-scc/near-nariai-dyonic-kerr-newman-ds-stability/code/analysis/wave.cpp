#include "grproof/v5/assumption_ledger.hpp"
#include <utility>
#include <flint/flint.h>
#include <flint/fmpz_mpoly_q.h>
#include <array>
#include <algorithm>
#include <iostream>
#include <stdexcept>
using grproof::Arb;
using grproof::v5::Ledger;
namespace exact {
static fmpz_mpoly_ctx_t ctx;
struct Q {
    fmpz_mpoly_q_t v;
    Q(long i=0) { fmpz_mpoly_q_init(v,ctx); fmpz_mpoly_q_set_si(v,i,ctx); }
    Q(const Q& x):Q() {fmpz_mpoly_q_set(v,x.v,ctx);}
    ~Q(){fmpz_mpoly_q_clear(v,ctx);}
    Q& operator=(const Q& x){fmpz_mpoly_q_set(v,x.v,ctx);return *this;}
    bool zero() const {return fmpz_mpoly_q_is_zero(v,ctx);}
};
#define BIN(sym,fun) Q operator sym(const Q& x,const Q& y){Q r;fun(r.v,x.v,y.v,ctx);return r;}
BIN(+,fmpz_mpoly_q_add)
BIN(-,fmpz_mpoly_q_sub)
BIN(*,fmpz_mpoly_q_mul)
Q operator/(const Q& x,const Q& y){
    if(y.zero()) throw std::domain_error("zero denominator");
    Q r;fmpz_mpoly_q_div(r.v,x.v,y.v,ctx);return r;
}
Q operator-(const Q& x){return 0-x;}
Q X(int i){Q r;fmpz_mpoly_q_gen(r.v,i,ctx);return r;}
Q diff(const Q& f,int i){
    Q n,d,u,w;
    fmpz_mpoly_set(fmpz_mpoly_q_numref(n.v),fmpz_mpoly_q_numref(f.v),ctx);
    fmpz_mpoly_set(fmpz_mpoly_q_numref(d.v),fmpz_mpoly_q_denref(f.v),ctx);
    fmpz_mpoly_derivative(fmpz_mpoly_q_numref(u.v),fmpz_mpoly_q_numref(f.v),i,ctx);
    fmpz_mpoly_derivative(fmpz_mpoly_q_numref(w.v),fmpz_mpoly_q_denref(f.v),i,ctx);
    return (u*d-w*n)/(d*d);
}

int checks=0;
// Exact chart and transport tests over the rational function field.
void eq(const Q& x,const Q& y,const char* why){
    grproof::require((x-y).zero(),why); ++checks;
}
void chart(bool bad_shift=false){
    Q r=X(0), z=X(1), a=X(2), h=X(3), Xi=1+h*a*a, S=1-z*z, Y=1+h*a*a*z*z;
    Q A=r*r+a*a, R=r*r+a*a*z*z, b=X(4), om=X(5), nu=X(6), m=X(7);
    Q sigma=X(8), E=sigma+(bad_shift?-1:1)*om*m, B=A*E-a*Xi*m, M=Xi*m-a*E*S;
    // Components in the coframe (lambda1,lambda2).
    Q alpha=-B/R, beta=M/R, l1t=1-a*S*om/Xi, l2t=A*om/Xi-a;
    eq(alpha*l1t+beta*l2t,-sigma,"stationary shift");
    eq((-alpha*a*S+beta*A)/Xi,m,"angular component");
    Q D=X(9), H=(1-b*b)/D, zeta=X(10), L=Y*S*zeta*zeta+M*M/(S*Y);
    eq(-D*H-b*b,-1,"regular radial determinant");
    Q p=(D*nu*nu-2*b*B*nu-H*B*B+L)/2;
    eq(R*(-R*H*alpha*alpha+2*b*alpha*nu+D/R*nu*nu+Y*S/R*zeta*zeta+R/(Y*S)*beta*beta)/2,
       p,"regular dual");
    eq((D*(nu-b*B/D)*(nu-b*B/D)-B*B/D+L)/2,p,"BL pullback");
    Q u=X(11), tau=X(12), chartb=1-2*u+tau*u*(1-u);
    eq(1-chartb*chartb,u*(1-u)*(4-2*tau*(1-2*u)-tau*tau*u*(1-u)),"chart division");
    // Monopole cancellation and full field in the regular chart.
    Q qe=Xi*X(13), qm=Xi*X(14);
    Q pot_t=-(qe*r*l1t+qm*z*l2t)/R, pot_phi=(qe*r*a*S-qm*z*A)/(R*Xi)+X(14)*z;
    Q U=(qe*(r*r-a*a*z*z)-qm*2*a*r*z)/(R*R);
    Q V=(qm*(r*r-a*a*z*z)+qe*2*a*r*z)/(R*R);
    eq(pot_phi,S*(qe*r*a-qm*z*a*a)/(Xi*R),"axis regularity");
    eq(diff(pot_t,0),U*l1t,"F_rt");
    eq(diff(pot_t,1),-V*l2t,"F_zt");
    eq(diff(pot_phi,0),-U*a*S/Xi,"F_rphi");
    eq(diff(pot_phi,1)-X(14),-V*A/Xi,"F_zphi");
    eq(U*U+V*V,(qe*qe+qm*qm)/(R*R),"dyonic radius");
    Q x=X(15), c=X(16), d=1+x+c, W=1+x+x*x+c*d+a*a, q2=x*c*d/W-a*a;
    eq(A*(1-r*r/W)-r*((1+a*a)*(1-1/W)+q2)+q2,
        (r-1)*(c-r)*(r-x)*(r+d)/W,"horizon factorization");
    Q Ed=X(17), J2=Ed*Ed-D/A;
    eq(A*A*(J2-Ed*Ed)/D + a*a*S*(Y-Ed*Ed+Ed*Ed)/Y,-R,"timelike damping");
    Q v=D*nu-b*B;
    eq(diff(p,6),v,"velocity");
    eq(v*v-(B*B-D*L),2*D*p,"radial identity");
    eq(-diff(p,8),A*(b*nu+H*B)+a*M/Y,"regular time rate");
    Q ell=X(18), J=(1-h*a*a)*ell+2*a*E*(Xi*m-a*E), N=a*a*(h*ell+E*E);
    eq(Y*S*ell-M*M,ell-(Xi*m-a*E)*(Xi*m-a*E)-J*z*z-N*z*z*z*z,"polar oscillator");
    // D and beta now polynomials of r with arbitrary first two jets.
    D=X(19)+X(20)*r+X(21)*r*r; b=X(22)+X(23)*r;
    Q radial=B*B-D*ell;
    v=D*nu-b*B;
    p=(v*v-radial)/(2*D);
    eq(diff(p,6)*diff(v,0)-diff(p,0)*diff(v,6),diff(radial,0)/2+diff(D,0)*p,
       "Hamilton acceleration");
    eq(diff(diff(radial,0),0),8*r*r*E*E+4*E*B-diff(diff(D,0),0)*ell,"convexity identity");
    // A scalar density change on half densities for the principal jet a0 D^2.
    Q f=X(24), df=X(25), a0=X(27), da=X(28), sub=X(29), chi=X(30);
    eq(f*(sub-da*chi)-a0*df*chi + (df*a0+f*da)*chi,f*sub,"density rescaling");
    Q K=X(24), eta=X(25), weight=1+8*K/eta;
    eq(eta*weight-7*K,eta+K,"upper block rescaling");
    Q degree=X(26), freqIm=X(27), horizonW=X(28), beta0=X(29), iA=X(30);
    Q kappa=beta0/(2*iA);
    // Signed d_f H_G log d_f, d_f H_G t and the radial commutator.
    // hsg is beta(i), cone is the sign of the time rate. beta0=|D'|.
    for(int hsg: {-1,1})for(int cone: {-1,1}){
        Q nf=hsg*cone/chi;
        Q Hnu=-hsg*beta0*nf*nf/R, Ht=2*hsg*iA*nf/R;
        eq(-cone*chi*Hnu/nf,beta0/R,"radial scale");
        eq(cone*chi*Ht,beta0/(R*kappa),"horizon time");
        Q signedSkew=horizonW*Ht;
        Q bulk=cone*chi*((degree-Q(1)/2)*Hnu/nf+signedSkew-freqIm*Ht);
        eq(bulk,-beta0/R*(degree-Q(1)/2+(freqIm-horizonW)/kappa),"radial commutator");
        Q dual=cone*chi*((1-degree-Q(1)/2)*Hnu/nf-signedSkew+freqIm*Ht);
        eq(dual,-bulk,"dual complement");
    }
}
using Vec=std::array<Q,4>;
using Mat=std::array<Vec,4>;
using Cube=std::array<Mat,4>;
using Col=std::array<Q,14>;
#define FOR(i) for(int i=0;i<4;i++)
// In the null frame (k,N,e2,e3), g and g^{-1} exchange 0,1 with minus signs.
int bar(int i){return (i<2)?1-i:i;}
int s(int i){return (i<2)?-1:1;}
int g(int i,int j){return (j==bar(i))?s(i):0;}
Vec raise(const Vec& a){Vec b;FOR(i)b[i]=s(i)*a[bar(i)]; return b;}
Q dot(const Vec& a,const Vec& b){Q q;FOR(i)q=q+a[i]*b[i]; return q;}
Q tr(const Mat& a){Q q;FOR(i)q=q+s(i)*a[i][bar(i)]; return q;}
Mat rev(const Mat& a){
    Mat b; Q t=tr(a); FOR(i)FOR(j)b[i][j]=a[i][j]-g(i,j)*t/2; return b;
}
struct Wave {Mat h;Vec a;};
struct Jet {
    Vec C;
    Q L;
    Mat f;
    Cube gamma;
    Jet(const Wave& u,const Vec& xi){
        Vec k=raise(xi); Mat G=rev(u.h);
        L=dot(k,u.a);
        FOR(i){
            C[i]=dot(k,G[i]);
            FOR(j){
                f[i][j]=xi[i]*u.a[j]-xi[j]*u.a[i];
                FOR(d)gamma[d][i][j]=s(d)*(xi[i]*u.h[j][bar(d)] +
                    xi[j]*u.h[i][bar(d)]-xi[bar(d)]*u.h[i][j])/2;
            }
        }
    }
};
void principal(bool bad=false){
    Wave u; Vec xi; int n=0;
    FOR(i){ for(int j=0;j<=i;j++)u.h[i][j]=u.h[j][i]=X(n++); u.a[i]=X(n++); xi[i]=X(14+i); }
    Jet jet(u,xi); Vec k=raise(xi); Q q=dot(k,xi);
    FOR(i){
        FOR(j){
            Q ric;
            FOR(d)ric=ric+xi[d]*jet.gamma[d][i][j]-xi[j]*jet.gamma[d][i][d];
            eq(2*ric-xi[i]*jet.C[j]-xi[j]*jet.C[i],-q*u.h[i][j],"metric principal");
        }
        Q ma;
        FOR(j)ma=ma-k[j]*jet.f[j][i];
        eq(ma-(bad?0:1)*xi[i]*jet.L,-q*u.a[i],"Maxwell principal");
    }
}
Wave lift(const Col& x){
    // phi, alpha_y, Wy(2), beta_y, H22, H23, B(2), alpha_C, Wc(2), beta_C, L.
    Wave u;
    u.a={x[13],-x[0],x[7],x[8]};
    u.h[0]={-x[12],x[4],x[10],x[11]};
    u.h[1]={x[4],2*x[1],-x[2],-x[3]};
    u.h[2]={x[10],-x[2],x[5]-x[9],x[6]};
    u.h[3]={x[11],-x[3],x[6],-x[5]-x[9]};
    return u;
}
Col split(const Wave& u){
    const Mat& h=u.h;
    return {-u.a[1],h[1][1]/2,-h[1][2],-h[1][3],h[1][0],(h[2][2]-h[3][3])/2,
            h[2][3],u.a[2],u.a[3],-(h[2][2]+h[3][3])/2,h[0][2],h[0][3],-h[0][0],u.a[0]};
}
enum Mutation {none, noStress, noGamma1, noGamma2, reverseMaxwell, noTrace, flipScalar, noBoost, badNorm};
void transport(int sign, Mutation mutation=none,bool adapted=false){
    Col x; for(int j=0;j<14;j++)x[j]=X(j);
    Wave u=lift(x);
    Col initial=split(u);
    for(int j=0;j<14;j++)eq(initial[j],x[j],"null frame inverse");
    Mat F; int n=14;
    FOR(i)for(int j=i+1;j<4;j++){F[i][j]=X(n++);F[j][i]=-F[i][j];}
    Vec V={X(20),X(21),X(22),X(23)};
    if(adapted)V[2]=V[3]=0;
    Vec Vb=raise(V);
    Q la=X(24),mu=X(25),e=X(26),kap=X(27),d2=X(28),d3=X(29),rot=X(30),b=X(31);
    Vec xi={0,-sign,0,0}, k=raise(xi);
    Jet j(u,xi);
    Vec C=raise(j.C), A=raise(u.a), v,z;
    FOR(i){v[i]=sign*F[0][i];z[i]=dot(F[i],A);}
    Mat Z;
    FOR(i)FOR(l)Z[i][l]=(Vb[i]*j.C[l]+Vb[l]*j.C[i])/2-e*g(i,l)*dot(j.C,V);
    Mat GZ=rev(Z);
    // B^a xi_a / 2 before reversing the flow or moving the frame.
    Wave w;
    Q fF;
    FOR(i)FOR(l)fF=fF+s(i)*s(l)*j.f[i][l]*F[bar(i)][bar(l)];
    Vec vv=raise(v);
    FOR(i){
        FOR(l){
            Q stress=-g(i,l)*fF/2;
            FOR(c)stress=stress+s(c)*(j.f[i][c]*F[l][bar(c)]+F[i][c]*j.f[l][bar(c)]);
            if(mutation==noStress)stress=0;
            eq(stress,xi[i]*z[l]+xi[l]*z[i]+v[i]*u.a[l]+v[l]*u.a[i]-g(i,l)*dot(v,A),"stress jet");
            w.h[i][l]=-2*stress+la*(mutation==noTrace?Z[i][l]:GZ[i][l]);
        }
        Q term1,term2,raw;
        FOR(a)FOR(d){
            term1=term1+s(a)*j.gamma[d][bar(a)][a]*F[d][i];
            term2=term2+s(a)*j.gamma[d][bar(a)][i]*F[a][d];
        }
        if(mutation!=noGamma1)raw=raw+term1;
        if(mutation!=noGamma2)raw=raw+term2;
        if(mutation==reverseMaxwell)raw=-raw;
        eq(raw,-dot(C,F[i])+dot(u.h[i],vv),"current jet");
        w.a[i]=(raw+(mutation==flipScalar?-1:1)*mu*Vb[i]*j.L)/2;
    }
    // Before changing to a moving frame, check both constraint tensors.
    Vec dC; Mat Gh=rev(w.h); Q dV=dot(V,xi);
    FOR(i){
        dC[i]=dot(Gh[i],k);
        eq(dC[i],-2*v[i]*j.L+la*(dV*j.C[i]+Vb[i]*dot(j.C,k)-2*e*xi[i]*dot(j.C,V))/2,
           "metric constraint");
    }
    eq(dot(w.a,k),mu*dV*j.L/2,"scalar constraint");
    // All frame derivatives per unit future time. Horizon boost kap,
    // arbitrary null rotations d2,d3 and skew screen rotation rot.
    Mat M;
    M[0][0]=(mutation==noBoost?Q(0):kap); M[1][1]=-M[0][0];
    M[1][2]=M[2][0]=d2; M[1][3]=M[3][0]=d3; M[2][3]=rot; M[3][2]=-rot;
    FOR(i){
        w.a[i]=w.a[i]/(sign*b) + dot(M[i],u.a);
        FOR(l)w.h[i][l]=w.h[i][l]/(sign*b) + dot(M[i],u.h[l]) + dot(M[l],u.h[i]);
    }
    Col y=split(w),diag;
    Q d=Vb[0], a2=F[0][2], a3=F[0][3];
    diag[0]=-kap*x[0]; diag[1]=-2*kap*x[1];
    diag[2]=-kap*x[2]+rot*x[3]; diag[3]=-kap*x[3]-rot*x[2]; diag[4]=0;
    diag[5]=-2*(a2*x[7]-a3*x[8])/b+2*rot*x[6];
    diag[6]=-2*(a2*x[8]+a3*x[7])/b-2*rot*x[5];
    diag[7]=(x[5]*a2+x[6]*a3)/(2*b)+rot*x[8];
    diag[8]=(x[6]*a2-x[5]*a3)/(2*b)-rot*x[7];
    diag[9]=la*(1-2*e)*d*x[9]/(2*b);
    diag[10]=(kap+la*d/(2*b))*x[10]+rot*x[11];
    diag[11]=(kap+la*d/(2*b))*x[11]-rot*x[10];
    diag[12]=(2*kap+la*d/b)*x[12];
    diag[13]=(kap+mu*d/(2*b))*x[13];
    int block[14]={0,0,1,1,2,3,3,3,3,4,5,5,6,7};
    for(int i=0;i<14;i++){
        Q upper;
        for(int j=0;j<14;j++)if(block[i]<block[j])upper=upper+diff(y[i],j)*x[j];
        eq(y[i]-upper,diag[i],"moving flag");
    }
    eq(2*(x[5]*diag[5]+x[6]*diag[6])+(mutation==badNorm?1:8)*(x[7]*diag[7]+x[8]*diag[8]),
       0,"screen energy");
    if(!adapted)return;
    // Every remaining term in the upper triangular part in the V-adapted frame.
    Col U; Q t=V[0],c=x[9],l=x[13],j0=x[12],v0=-F[0][1],cv=d*c-t*j0;
    U[0]=(c*v0-x[10]*F[2][1]-x[11]*F[3][1]-v0*x[4]+x[2]*a2+x[3]*a3+mu*t*l)/(2*b)
          -x[7]*d2-x[8]*d3;
    U[1]=(2*(F[1][2]*x[7]+F[1][3]*x[8])+la*t*c/2)/b-x[2]*d2-x[3]*d3;
    for(int i=2;i<=3;i++){
        Q dA=i==2?d2:d3, Hu=i==2?x[5]*d2+x[6]*d3:x[6]*d2-x[5]*d3;
        Q Hw=i==2?x[5]*a2+x[6]*a3:x[6]*a2-x[5]*a3;
        U[i]=(-2*(F[i][2]*x[7]+F[i][3]*x[8])+2*l*F[i][1]-2*v0*x[i+5]+la*t*x[i+8]/2)/b
              -Hu+(c-x[4])*dA;
        U[i+5]=(x[10]*F[2][i]+x[11]*F[3][i]+j0*F[1][i]+v0*x[i+8])/(2*b)+l*dA;
        U[i+8]=-2*F[0][i]*l/b-j0*dA;
        eq(diag[i+5],Hw/(2*b)+(i==2?rot*x[8]:-rot*x[7]),"screen feedback");
    }
    U[4]=(2*l*v0-la*e*cv)/b+x[10]*d2+x[11]*d3;
    U[5]=d2*x[10]-d3*x[11]; U[6]=d2*x[11]+d3*x[10];
    U[9]=-la*(1-2*e)*t*j0/(2*b)-2*v0*l/b-x[10]*d2-x[11]*d3;
    for(int i=0;i<14;i++)eq(y[i]-diag[i],U[i],"adapted upper block");
}
void run(Ledger& out){
    checks=0;
    auto mark=[&](const std::string& tag){
        out.require(tag+"_"+std::to_string(checks),checks>0); checks=0;
    };
    chart(); mark("chart");
    principal(); mark("off_shell_principal");
    transport(1); mark("future_transport");
    transport(-1); mark("past_transport");
    transport(1,none,true); mark("future_adapted");
    transport(-1,none,true); mark("past_adapted");
    out.reject("wrong_shift","stationary shift",[]{chart(true);});
    out.reject("drop_Lorenz","Maxwell principal",[]{principal(true);});
    for(int sign: {1,-1}){
        auto reject=[&](Mutation m, const std::string& name, const std::string& why){
            out.reject(name+(sign==1?"_plus":"_minus"),why,[&]{transport(sign,m);});
        };
        reject(noStress,"drop_stress","stress jet");
        reject(noGamma1,"drop_connection_1","current jet");
        reject(noGamma2,"drop_connection_2","current jet");
        reject(reverseMaxwell,"reverse_cross","current jet");
        reject(noTrace,"drop_trace_reversal","metric constraint");
        reject(flipScalar,"reverse_scalar_damping","scalar constraint");
        reject(noBoost,"freeze_boost","moving flag");
        reject(badNorm,"equal_screen_weights","screen energy");
    }
}
}

Arb q(long n,long d=1000){return Arb(n)/d;}
Arb sq(const Arb& x){return x*x;}
void bounds(Ledger& o){
    using grproof::hull;
    using grproof::sqrt;
    auto lt=[&](const std::string& id,const Arb& x,const Arb& y){o.lt(id,x,y);};
    const Arb xl=q(210),xh=q(220),cl=q(1010),ch=q(1030),al=q(200),ah=q(210);
    const Arb lo=cl-1, hi=ch-1, wl=q(3500), wh=q(3630), Al=q(1040), Ah=q(1105);
    // Numerators scaled by 10000 to retain exact ties at upper endpoints.
    auto W=[](long x,long c,long a){return 10000+100*x+x*x+c*(100+x+c)+a*a;};
    lt("W_min",35000,W(21,101,20));
    o.require("upper_W_tie",W(22,103,21)==36300);
    o.require("A_ties",100*100+20*20==10400 && 103*103+21*21==11050);
    lt("Xi",1+sq(ah)/wl,q(1013));
    lt("sqrtXi",q(1013),sq(q(1007)));
    lt("charge_radius_sq",q(85),xl*cl*(1+xl+cl)/wh-sq(ah));
    lt("unit_ratio",wh/wl,sq(q(1020)));
    const Arb kl=q(690), kh=q(770), kp=q(1170), kpp=q(572);
    lt("K_min",kl,(1-xh)*(2+xl+cl)/wh);
    lt("K_max",(ch-xl)*(1+xh+2*ch)/wl,kh);
    lt("K_prime",(3*ch+1)/wl,kp);
    lt("K_second",2/wl,kpp);
    lt("D_concavity",-2*kl+2*hi*kp+sq(hi)*kpp/4,-q(1300));
    const Arb taulim=q(14);
    lt("tau_min",-taulim,hi*(1/(ch-xl)+1/(1+xh+2*ch)-2*ch/Al));
    lt("tau_max",1/(1-xh)+1/(2+xl+cl)-2/Ah,0);
    lt("stationary_center",taulim/8,q(2));
    const Arb eps=q(10),rmin=1-eps*hi,rmax=ch+eps*hi;
    Arb x=hull(xl,xh),c=hull(cl,ch),a=hull(al,ah),r=hull(rmin,rmax);
    Arb w=1+x+x*x+c*(1+x+c)+a*a, k=(r-x)*(r+1+x+c)/w;
    lt("collar_K_min",q(680),k); lt("collar_K_max",k,1);
    lt("collar_A",1,r*r+a*a);
    lt("collar_beta_error",2*taulim*(1+2*eps)+sq(taulim)/4,q(40));
    lt("collar_beta_orientation",taulim*eps*(1+eps),1);
    lt("temporal",sq(ah),q(3960)/sq(hi));
    lt("exit_D",0,sq(lo)*eps*q(680));
    lt("Ed_squared",sq(hi)*kh/(4*Al),1);
    lt("convexity_cross",4*ah*q(1007),q(846));
    lt("convexity_L",q(1110),q(1300)-sq(q(846))/4);
    const Arb Emax=q(225), DK=q(878), Bmin=q(329);
    lt("sqrtK",kh,sq(DK));
    lt("Emax",hi*DK/2+ah*q(1007),Emax);
    lt("trap_location",4*ch*Emax*DK/2+hi*kp/4,kl*q(610));
    lt("trap_B",sq(Bmin),q(195)*q(805)*kl);
    const Arb shift=2*ch*q(307)*Emax;
    lt("trap_sign",shift,Bmin);
    lt("sigma_min",q(160),(Bmin-shift)/Ah);
    lt("sigma_max",(DK/2+shift)/Al,q(600));
    lt("time_min",78,Al/(hi*DK/2)-ah);
    lt("time_max",Ah/(lo*Bmin)+ah,340);
    lt("polar_J",q(880),1-q(13)-2*ah*Emax*(q(1007)+ah*Emax));
    lt("polar_N",0,sq(al)/wh);
    const Arb rate=q(740), slow=q(2), sigmaMax=q(600)*hi, sigmaMin=q(160)*lo;
    lt("normal_rate",sq(rate),q(1110)/2);
    lt("bracket",q(15,1000000),2*rate*sq(lo*Bmin));
    lt("time_expansion",slow,rate/340);
    lt("G_expansion",70,2*rate/(Ah*sigmaMax));
    lt("Mino_expansion",41,rate/sigmaMax);
    // |H_p t| < 340/.0016 = 212500 with L=1 and then |sigma|=1.
    o.require("time_scale_ties",340*100000==212500*160 && 2*212500==425000);
    lt("normalized_time_Mino",(Ah/(lo*Bmin)+ah)/sigmaMin,212500);
    lt("normalized_time_G",2*(Ah/(lo*Bmin)+ah)/sigmaMin,425000);
    const Arb tol=q(1,1000000),depth=tol;
    lt("weight_contraction",7,8);
    lt("time_skew",tol+depth,slow/2);
    lt("Mino_skew",212500*(tol+depth),20);
    lt("G_skew",425000*(tol+depth),35);
    const Arb kappa=q(3), kmax=q(371), Edmin=q(395);
    lt("radial_beta0",q(6),lo*kl/Ah);
    lt("surface_gravity_min",kappa,lo*kl/(2*Ah));
    lt("surface_gravity_max",kh/(2*Al),kmax);
    lt("horizon_Ed",sq(Edmin),kl/(4*Ah));
    lt("trace_coefficient",0,1-2*q(1,32));
    lt("horizon_W_rate",kmax-2*Edmin/2,0);
    lt("horizon_j_rate",2*kmax-2*Edmin,0);
    lt("horizon_scalar_rate",kmax-2*Edmin/2,0);
    lt("horizon_Q_growth",tol/kappa,q(250));
    lt("primal_radial_margin",5,6-q(750)-depth/kappa);
    lt("dual_radial_margin",1-6+5,1-q(750)-depth/kappa);
    o.ball("time_margin",slow/2-depth-tol);
    o.ball("Mino_margin",q(41,2)-212500*(depth+tol));
    o.ball("G_margin",35-425000*(depth+tol));
    o.ball("radial_margin",6-q(750)-depth/kappa);
    o.ball("sigma_margin",(Bmin-shift)/Ah-q(160));
    auto reject=[&](const std::string& key, const Arb& lhs,const Arb& rhs){
        o.reject(key,"undecided inequality "+key,[&](){
            Ledger bad; bad.lt(key,lhs,rhs);
        });
    };
    reject("wrong_weight_order",7,6);
    reject("wide_strip",425000*(tol+q(1)),35);
    reject("low_order",q(750)+depth/kappa,q(500));
    reject("reverse_damping",kmax+2*Edmin/2,0);
    reject("weak_coupling",kmax-Edmin/2,0);
    reject("large_trace",0,1-2*q(750));
}
void record(Ledger& ledger,const Ledger* prior){
    exact::run(ledger); bounds(ledger);
    std::cout << ledger.record(prior) << "\n";
}
int main(){
    fmpz_mpoly_ctx_init(exact::ctx,32,ORD_LEX);
    {
        Ledger low; record(low,nullptr);
        grproof::Precision hi(512);
        Ledger high; record(high,&low);
    }
    fmpz_mpoly_ctx_clear(exact::ctx);
    flint_cleanup();
    std::cout<<"WAVE PASS\n";
}
