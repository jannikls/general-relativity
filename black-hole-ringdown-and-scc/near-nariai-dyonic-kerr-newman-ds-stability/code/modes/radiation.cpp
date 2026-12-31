// Abstract tetrad and independent elimination in BL coordinates.
// Rat wrapper follows the reference background certificate.
#include <flint/flint.h>
#include <flint/fmpz_mpoly_q.h>
#include "grproof/arb_core.hpp"
#include <array>
#include <algorithm>
#include <iostream>
#include <stdexcept>
static fmpz_mpoly_ctx_t ctx;
struct Rat {
    fmpz_mpoly_q_t v;
    Rat(long i=0) { fmpz_mpoly_q_init(v,ctx); fmpz_mpoly_q_set_si(v,i,ctx); }
    Rat(const Rat& x):Rat() {fmpz_mpoly_q_set(v,x.v,ctx);}
    ~Rat(){fmpz_mpoly_q_clear(v,ctx);}
    Rat& operator=(const Rat& x){fmpz_mpoly_q_set(v,x.v,ctx);return *this;}
    bool zero() const {return fmpz_mpoly_q_is_zero(v,ctx);}
};
#define BIN(sym,fun) Rat operator sym(const Rat& x,const Rat& y){Rat r;fun(r.v,x.v,y.v,ctx);return r;}
BIN(+,fmpz_mpoly_q_add)
BIN(-,fmpz_mpoly_q_sub)
BIN(*,fmpz_mpoly_q_mul)
Rat operator/(const Rat& x,const Rat& y){
    if(y.zero()) throw std::domain_error("zero denominator");
    Rat r;fmpz_mpoly_q_div(r.v,x.v,y.v,ctx);return r;
}
Rat operator-(const Rat& x){return 0-x;}
Rat var(int i){Rat r;fmpz_mpoly_q_gen(r.v,i,ctx);return r;}
Rat diff(const Rat& f,int i){
    Rat n,d,u,w;
    fmpz_mpoly_set(fmpz_mpoly_q_numref(n.v),fmpz_mpoly_q_numref(f.v),ctx);
    fmpz_mpoly_set(fmpz_mpoly_q_numref(d.v),fmpz_mpoly_q_denref(f.v),ctx);
    fmpz_mpoly_derivative(fmpz_mpoly_q_numref(u.v),fmpz_mpoly_q_numref(f.v),i,ctx);
    fmpz_mpoly_derivative(fmpz_mpoly_q_numref(w.v),fmpz_mpoly_q_denref(f.v),i,ctx);
    return (u*d-w*n)/(d*d);
}
using R=Rat;
int checks=0,controls=0;
void eq(const R& z,const char *label) {
    if(!z.zero()) throw std::runtime_error(label);
    ++checks;
}
void control(const R& z,const char *label){
    if(z.zero()) throw std::runtime_error(label);
    ++controls;
}
void stage(const char *label){
    static int prev=0;
    std::cout << label << " " << checks-prev << std::endl;
    prev=checks;
}
using Vec=std::array<R,4>;
using Mat=std::array<Vec,4>;
using Cube=std::array<Mat,4>;
constexpr int eps[4]={-1,-1,1,1};
#define FOR(i) for(int i=0;i<4;i++)
int g(int i,int j){return (j==(i^1)) * eps[i];}
// Gamma_ijk = <e_i, nabla_k e_j>. bar variables independent.
struct Spin { R kap,sig,ro,tau,mu,pi,nu,la,ep,ga,be,al; };
Spin symbols(int i){
    return {var(i),var(i+1),var(i+2),var(i+3),var(i+4),var(i+5),var(i+6),var(i+7),
            var(i+8),var(i+9),var(i+10),var(i+11)};
}
Cube connection(const Spin& s,const Spin& b){
    Cube A;
    Vec w={s.ep,s.ga,s.be,s.al},u={b.ep,b.ga,b.al,b.be};
    A[2][0]={-s.kap,-s.tau,-s.sig,-s.ro};
    A[3][0]={-b.kap,-b.tau,-b.ro,-b.sig};
    A[3][1]={s.pi,s.nu,s.mu,s.la};
    A[2][1]={b.pi,b.nu,b.la,b.mu};
    FOR(k){
        A[0][1][k]=w[k]+u[k]; A[2][3][k]=u[k]-w[k];
        A[1][0][k]=-A[0][1][k]; A[3][2][k]=-A[2][3][k];
        for(int i:{2,3})for(int j:{0,1})A[j][i][k]=-A[i][j][k];
    }
    return A;
}
Cube raised(const Cube& A){
    Cube C;
    FOR(i)FOR(j)FOR(k)C[i][j][k]=eps[i]*A[i^1][j][k];
    return C;
}
int pairIndex(int i,int j){return i==0?j-1:(i==1?j+1:5);}
void formal(){
    Spin s=symbols(0),b=symbols(12);
    auto [kap,sig,ro,tau,mu,pi,nu,la,ep,ga,be,al]=s;
    Cube A=connection(s,b),C=raised(A);
    R a0=var(24),a1=var(25),a2=var(26),a3=var(27),a4=var(28);
    R b0=var(29),b1=var(30),b2=var(31),b3=var(32),b4=var(33);
    R ph=var(34),lam=var(35);
    R table[6][6]={
      {a2+b2,a1,b1,-b3,-a3,b2-a2},
      {0,a0,0,0,-a2,-a1},
      {0,0,b0,-b2,0,b1},
      {0,0,0,b4,0,-b3},
      {0,0,0,0,a4,a3},
      {0,0,0,0,0,a2+b2}};
    auto W=[&](int i,int j,int k,int l)->R{
        if(i==j||k==l)return 0;
        int p=pairIndex(std::min(i,j),std::max(i,j));
        int q=pairIndex(std::min(k,l),std::max(k,l));
        return ((i<j)==(k<l)?1:-1)*table[std::min(p,q)][std::max(p,q)];
    };
    Mat Ric;
    FOR(j)FOR(l){
        FOR(i)FOR(k)eq(W(i,j,k,l)+W(i,k,l,j)+W(i,l,j,k),"algebraic Bianchi");
        R tr; FOR(i)tr=tr+eps[i]*W(i,j,i^1,l);
        eq(tr,"Weyl trace");
        Ric[j][l]=lam*g(j,l)+2*ph*(l==(j^1));
    }
    auto Rm=[&](int i,int j,int k,int l){
        auto S=[&](int p,int q){return (Ric[p][q]-2*lam*g(p,q)/3)/2;};
        return W(i,j,k,l)+g(i,k)*S(j,l)-g(j,k)*S(i,l)-g(i,l)*S(j,k)+g(j,l)*S(i,k);
    };
    FOR(j)FOR(l){
        R tr; FOR(i)tr=tr+eps[i]*Rm(i,j,i^1,l);
        eq(tr-Ric[j][l],"Ricci trace");
    }
    stage("Weyl_table_and_Ricci");
    auto d=[&](int i,const R& f){
        R r;
        for(int j=0;j<35;j++)r=r+diff(f,j)*var(36+35*i+j);
        return r;
    };
    auto bracket=[&](int i,int j,int k){return C[k][j][i]-C[k][i][j];};
    Vec y={ro,-mu,tau,-pi};
    // F01=u+v,F32=u-v. u and v are unrelated symbols.
    R u=var(176),v=var(177);
    for(int q:{1,-1}){
        Mat U; U[0][1]=1;U[1][0]=-1;U[2][3]=-q;U[3][2]=q;
        Vec logder=q==1?y:Vec{b.ro,-b.mu,-b.pi,b.tau};
        auto row=[&](int i,int j,int k){
            R z=2*logder[i]*U[j][k];
            FOR(l)z=z-U[l][k]*bracket(i,j,l);
            return z;
        };
        FOR(i)FOR(j)FOR(k)if(i<j&&j<k)
            eq(row(i,j,k)+row(j,k,i)+row(k,i,j),"Maxwell log derivatives");
    }
    Mat F,stress;
    F[0][1]=u+v;F[1][0]=-F[0][1];F[3][2]=u-v;F[2][3]=-F[3][2];
    R trace;
    FOR(i)FOR(j){
        FOR(k)stress[i][j]=stress[i][j]+eps[k]*F[i][k]*F[j][k^1];
        trace=trace+g(i,j)*stress[i][j];
    }
    FOR(i)FOR(j)eq(stress[i][j]-g(i,j)*trace/4-2*u*v*(j==(i^1)),"Ricci alignment");
    stage("Maxwell_and_stress");
    // Algebraic reconstruction from arbitrary metric and 2-form jets in
    // the electric background null frame. Bars remain independent.
    Mat h,f0,Z0,E0,moved;
    int index=0;
    FOR(i)FOR(j)if(i<=j)h[i][j]=h[j][i]=var(index++);
    FOR(i)FOR(j)if(i<j){
        f0[i][j]=var(index++);
        f0[j][i]=-f0[i][j];
    }
    FOR(i)FOR(j){
        moved[i][j]=f0[i][j];
        FOR(k)moved[i][j]=moved[i][j]-eps[k]*(h[i][k^1]*F[k][j]+h[j][k^1]*F[i][k])/2;
    }
    Z0[0][2]=-moved[0][2]/(2*u); Z0[0][3]=-moved[0][3]/(2*v);
    Z0[1][2]= moved[1][2]/(2*v); Z0[1][3]= moved[1][3]/(2*u);
    for(int i:{0,1})for(int j:{2,3})Z0[j][i]=-Z0[i][j];
    FOR(i)FOR(j)E0[i][j]=eps[j]*(Z0[i][j^1]-h[i][j^1]/2);
    FOR(i)FOR(j){
        R a=h[i][j],b1=f0[i][j];
        FOR(k){
            a=a+E0[i][k]*g(k,j)+E0[j][k]*g(i,k);
            b1=b1+E0[i][k]*F[k][j]+E0[j][k]*F[i][k];
        }
        eq(a,"adapted Gram");
        if(i<2&&j>=2){
            eq(b1,"adapted mixed components");
            control(moved[i][j],"unadapted defect");
        }
    }
    stage("adapted_tetrad_variation");
    auto DR=[&](int l,int a,int b0,int c,int e){
        R z=d(l,Rm(a,b0,c,e));
        FOR(j)z=z-C[j][a][l]*Rm(j,b0,c,e)-C[j][b0][l]*Rm(a,j,c,e)
                 -C[j][c][l]*Rm(a,b0,j,e)-C[j][e][l]*Rm(a,b0,c,j);
        return z;
    };
    auto DRic=[&](int k,int i,int j){
        R z=d(k,Ric[i][j]);
        FOR(l)z=z-C[l][i][k]*Ric[l][j]-C[l][j][k]*Ric[i][l];
        return z;
    };
    auto B=[&](int j,int k,int l){
        R z=DRic(l,j,k)-DRic(k,j,l);
        FOR(i)z=z+eps[i]*DR(i^1,i,j,k,l);
        return z;
    };
    auto RI=[&](int k,int l){
        R z=d(k,A[2][0][l])-d(l,A[2][0][k])-Rm(2,0,k,l);
        FOR(i)z=z+A[2][i][k]*C[i][0][l]-A[2][i][l]*C[i][0][k]
                 -A[2][0][i]*bracket(k,l,i);
        return z;
    };
    R compat=d(2,ro)-d(0,tau);
    FOR(i)compat=compat-y[i]*bracket(2,0,i);
    eq(-B(0,0,2)-(d(3,a0)+(pi-4*al)*a0-d(0,a1)+(4*ro+2*ep)*a1-(3*a2-2*ph)*kap),"Bianchi I");
    eq(-B(2,0,2)-(d(1,a0)+(mu-4*ga)*a0-d(2,a1)+(4*tau+2*be)*a1-(3*a2+2*ph)*sig),"Bianchi II");
    eq(-RI(0,2)-(d(0,sig)+(-ro-b.ro-3*ep+b.ep)*sig-d(2,kap)+(tau-b.pi+b.al+3*be)*kap-a0),"optical");
    eq(RI(0,1)-RI(2,3)-compat-
        (d(1,kap)+(-3*ga-b.ga-2*mu+b.mu)*kap-d(3,sig)+(3*al-b.be+b.tau+2*pi)*sig+2*a1),"compatibility");
    control(compat,"dropped compatibility"); control(4*ph*kap,"Bianchi I charge sign");control(4*ph*sig,"Bianchi II charge sign");
    stage("raw_NP_contractions");
}
using Pair=std::array<R,2>;
struct Block {R a,b,c,d;};
Block operator+(const Block& x,const Block& y){return{x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};}
Block operator*(const Block& x,const Block& y){return{x.a*y.a+x.b*y.c,x.a*y.b+x.b*y.d,
                                                          x.c*y.a+x.d*y.c,x.c*y.b+x.d*y.d};}
Block operator*(const R& x,const Block& y){return{x*y.a,x*y.b,x*y.c,x*y.d};}
Block operator-(const Block& x,const Block& y){return x+R(-1)*y;}
Block adj(const Block& x){return{x.d,-x.b,-x.c,x.a};}
Pair operator*(const Block& x,const Pair& y){return{x.a*y[0]+x.b*y[1],x.c*y[0]+x.d*y[1]};}
Pair operator-(const Pair& x,const Pair& y){return{x[0]-y[0],x[1]-y[1]};}
template<class F> Block apply4(F f,const Block& z){return {f(z.a),f(z.b),f(z.c),f(z.d)};}
void chart(){
    R I=var(0),T=var(1),H=var(2),V=var(3),M=var(4),r=var(5),x=var(6),a=var(7),h=var(8);
    R Q=var(9),e=var(10),om=var(11),az=var(12); // e is eta
    R f=r+I*a*x,l=r-I*a*x,R2=r*r+a*a*x*x,U=1-x*x,A=r*r+a*a,J=1+h*a*a,q=Q*Q;
    R D=A*(1-h*r*r)-2*M*r+q,B=U*(1+h*a*a*x*x),Dp=diff(D,5),Bp=diff(B,6);
    R rel[]={I*I+1,T*T-2,H*H-D,V*V-B,M*M*e-q*(e+1)*(1-h*a*a*e)};
    auto rem=[&](const R& z,int n){
        R a0=z,b0,c0;
        for(int j=0;j<n;j++){
            fmpz_mpoly_divrem(fmpz_mpoly_q_numref(b0.v),fmpz_mpoly_q_numref(c0.v),
                              fmpz_mpoly_q_numref(a0.v),fmpz_mpoly_q_numref(rel[j].v),ctx);
            a0=c0;
        }
        return a0;
    };
    auto test=[&](const R& z,const char *label,int n=4){
        R out=rem(z,n);
        if(!out.zero()){
            fmpz_mpoly_print_pretty(fmpz_mpoly_q_numref(out.v),nullptr,ctx);
            std::cout << std::endl;
        }
        eq(out,label);
    };
    auto tr=[&](const Block& z,const char *label,int n=5){
        for(const auto& v:{z.a,z.b,z.c,z.d})test(v,label,n);
    };
    auto dr=[&](const R& z){return diff(z,5)+diff(z,2)*Dp/(2*H);};
    auto dx=[&](const R& z){return diff(z,6)+diff(z,3)*Bp/(2*V);};
    Mat E;
    E[0]={A/D,1,0,a*J/D};
    E[1]={A/(2*R2),-D/(2*R2),0,a*J/(2*R2)};
    E[2]={I*a*U/(T*f*V),0,-V/(T*f),I*J/(T*f*V)};
    E[3]={-I*a*U/(T*l*V),0,-V/(T*l),-I*J/(T*l*V)};
    auto dir=[&](int i,const R& z){return E[i][1]*dr(z)+E[i][2]*dx(z);};
    auto spin=[&](int sign)->Spin{
        R i=sign*I,z=r+i*a*x,w=r-i*a*x;
        R ro=-1/w,mu=-D/(2*z*w*w),be=-Bp/(4*T*V*z),pi=i*a*V/(T*w*w);
        return {0,0,ro,-i*a*V/(T*R2),mu,pi,0,0,0,mu+Dp/(4*R2),be,pi+Bp/(4*T*V*w)};
    };
    Spin orig=spin(1),conj=spin(-1);
    Cube G=connection(orig,conj),C=raised(G);
    Vec L={1,0,0,-a*U/J},K={-a,0,0,A/J},pot;
    FOR(i)pot[i]=-Q*r*L[i]/R2;
    auto dd=[&](int i,const R& z)->R{return i==1?dr(z):(i==2?dx(z):R(0));};
    Mat met,F;
    FOR(i)FOR(j){
        met[i][j]=(B*K[i]*K[j]-D*L[i]*L[j])/R2;
        F[i][j]=dd(i,pot[j])-dd(j,pot[i]);
    }
    met[1][1]=R2/D;met[2][2]=R2/B;
    R u=Q/(2*l*l),v=Q/(2*f*f),psi=(q-M*f)/(f*l*l*l),ph=q/(2*R2*R2);
    Mat F0;F0[0][1]=u+v;F0[1][0]=-F0[0][1];F0[3][2]=u-v;F0[2][3]=-F0[3][2];
    FOR(i)FOR(j)if(i<=j){
        R m,y;
        FOR(k)FOR(t){
            m=m+met[k][t]*E[i][k]*E[j][t];
            y=y+F[k][t]*E[i][k]*E[j][t];
        }
        test(m-g(i,j),"tetrad");
        if(i<j)test(y-F0[i][j],"Maxwell components");
    }
    test(2*u*v-ph,"Phi11");
    FOR(i)FOR(j)if(i<j)FOR(k){
        R z=dir(i,E[j][k])-dir(j,E[i][k]);
        FOR(t)z=z-(C[t][j][i]-C[t][i][j])*E[t][k];
        test(z,"torsion");
    }
    stage("BL_tetrad_Maxwell_torsion");
    auto weyl=[&](int i,int j,int k,int t){
        R z=dir(k,G[i][j][t])-dir(t,G[i][j][k]);
        FOR(p)z=z+G[i][p][k]*C[p][j][t]-G[i][p][t]*C[p][j][k]-G[i][j][p]*(C[p][t][k]-C[p][k][t]);
        auto S=[&](int a0,int b0){return h*g(a0,b0)/2+ph*(a0==(b0^1));};
        return z-g(i,k)*S(j,t)+g(i,t)*S(j,k)+g(j,k)*S(i,t)-g(j,t)*S(i,k);
    };
    for(int i:{0,1}){
        test(weyl(i,i^2,i,i^2),"Weyl extreme");
        test(weyl(i,i^1,i,i^2),"Weyl next");
        test(weyl(i,i^2,i^3,i^1)-psi,"Weyl Coulomb");
    }
    stage("frame_curvature");
    auto prime=[](const Spin& t)->Spin{return {0,0,-t.mu,-t.pi,-t.ro,-t.tau,0,0,-t.ga,-t.ep,-t.al,-t.be};};
    Cube prim=connection(prime(orig),prime(conj));
    FOR(i)FOR(j)FOR(k)eq(prim[i][j][k]-G[i^1][j^1][k^1],"primed connection");
    stage("priming");
    R p=var(13),j=var(14),k=var(15),s=var(16);
    Vec raw={p,j,k,s},Yt={var(17),var(18),var(19),var(20)};
    for(int sign:{1,-1}){
        R Kr=sign*(a*J*az-A*om),W=sign*(J*az-a*U*om);
        R L0=W/V-Bp/V-3*I*a*V/l,N0=-W/V+Bp/(2*V)+3*I*a*V/l;
        R d=I*Kr/D+3/l,b=-I*Kr/D+2*Dp/D-3/l,Fc=3*(M-q/f),Gc=q*l/(f*f);
        Vec Yr={(2*(Fc-Gc)*s-Yt[1]-N0*j)/D-b*p,Yt[0]+L0*p+2*(Fc+Gc)*k-d*j,
                (2*f*j/(l*l)-Yt[3]-L0*s)/D-b*k,f*p/(l*l)+Yt[2]+N0*k-d*s};
        Spin S=sign==1?orig:prime(orig),Sb=sign==1?conj:prime(conj);
        Vec pair=sign==1?Vec{p,j/(T*l),T*l*l*k,l*l*s/f}:
                         Vec{D*D*p/(l*l*l*l),-T*D*j/(l*l*l),T*D*D*k/R2,-2*D*s/l};
        auto [P0,P1,Kp,Sp]=pair;
        auto op=[&](int i,const R& z){
            if(sign==-1)i^=1;
            R res=dir(i,z)+I*(az*E[i][3]-om*E[i][0])*z;
            FOR(n)res=res+diff(z,13+n)*(Yr[n]*E[i][1]-Yt[n]*E[i][2]/V);
            return res;
        };
        test(op(3,P0)+(S.pi-4*S.al)*P0-op(0,P1)+(4*S.ro+2*S.ep)*P1-(3*psi-2*ph)*Kp,"B1 jet");
        test(op(1,P0)+(S.mu-4*S.ga)*P0-op(2,P1)+(4*S.tau+2*S.be)*P1-(3*psi+2*ph)*Sp,"B2 jet");
        test(op(0,Sp)+(-S.ro-Sb.ro-3*S.ep+Sb.ep)*Sp-op(2,Kp)+(S.tau-Sb.pi+Sb.al+3*S.be)*Kp-P0,"R jet");
        test(op(1,Kp)+(-3*S.ga-Sb.ga-2*S.mu+Sb.mu)*Kp-op(3,Sp)+(3*S.al-Sb.be+Sb.tau+2*S.pi)*Sp+2*P1,"M jet");
        control(rem(2*ph*Kp,4),"charge dropped");
        stage(sign==1?"positive_all_first_jets":"negative_all_first_jets");
        R b0=-W/V+3*Bp/(4*V)+3*I*a*V/l,C0=I*Kr/H+3*H/l-3*Dp/(4*H);
        Block Id{1,0,0,1},X1{0,1,1,0},X2{0,-I,I,0},X3{1,0,0,-1};
        Block A0{0,-I*Q*l/(f*f),I*Q*f/(l*l),0},B0=I*Block{b0,Fc/Q,3*Q*f/(l*l),-b0};
        R Ar=r*r-e*a*a,Z=a*a*(x*x+e),nu=M*r-q,kap=q/e+h*a*a*q*e;
        R hr=(M*e*a*a-q*r)/(Q*Ar),ht=M*e*a*a/(Q*Z),z=sign*(a*(1+e)*om-J*az);
        R r0=3*Dp/(4*H)-3*r*H/Ar-I*Kr/H+2*I*a*q*H*z/(kap*Ar);
        R r1=3*I*(M*(r*r+e*a*a)-2*q*r)/(2*Q*Ar)+2*a*Q*nu*z/(kap*Ar);
        R t0=3*Bp/(4*V)-3*a*a*V*x/Z-W/V-2*a*a*q*V*z/(kap*Z);
        R t1=3*M*a*a*(x*x-e)/(2*Q*Z)+2*a*a*M*Q*x*z/(kap*Z);
        Block coupling=r0*Id+I*(r1*X2+t1*X1+t0*X3);
        auto X=[&](int n)->Block{
            return {(I*M*a*Ar*x-nu*Z)/f,I*Q*(a*V*Ar-n*Z*H)/f,
                    -I*Q*(a*V*Ar+n*Z*H)/l,(I*M*a*Ar*x+nu*Z)/l};
        };
        for(int n:{1,-1}){
            auto Tn=[&](int N,const Vec& v0)->Pair{
                return {v0[0]+N*I*v0[1]/H,-2*Q*(v0[2]+N*I*v0[3]/H)};
            };
            Vec jet;
            FOR(t)jet[t]=H*Yr[t]-I*n*Yt[t]+(5*Dp/(4*H)+I*n*Bp/(4*V))*raw[t]
                        -((t%2)?Dp*raw[t]/(2*H):R(0));
            Pair diff0=Tn(n,jet)-(R(n)*A0)*Tn(n,raw)-(C0*Id-n*B0)*Tn(-n,raw);
            for(const auto& v0:diff0)test(v0,"chiral jet");
            Block Xn=X(n);
            test(Xn.a*Xn.d-Xn.b*Xn.c+kap*Ar*Z,"frame determinant",5);
            tr(H*apply4(dr,Xn)+I*n*V*apply4(dx,Xn)-(H*r/Ar+I*n*V*a*a*x/Z)*Xn-
               R(n)*A0*Xn-n*(hr+ht)*Xn*X2,"transport");
            tr((C0*Id-n*B0)*X(-n)+Xn*(n==1?coupling:adj(coupling)),"coupling");
            stage(n==1?"chiral_plus":"chiral_minus");
        }
    }
}
void stressRotation(){
    // Orthonormal frame, orientation 0123. Test arbitrary F, independent of null frame.
    Mat F,G;
    int count=0;
    FOR(i)FOR(j)if(i<j){ F[i][j]=var(count++); F[j][i]=-F[i][j]; }
    auto s=[](int i){return i?1:-1;};
    auto parity=[](int i,int j,int k,int l){
        int seq[4]={i,j,k,l},val=1;
        FOR(a)FOR(b)if(a<b){
            if(seq[a]==seq[b])return 0;
            if(seq[a]>seq[b])val=-val;
        }
        return val;
    };
    FOR(i)FOR(j)FOR(k)FOR(l)G[i][j]=G[i][j]+parity(i,j,k,l)*s(k)*s(l)*F[k][l]/2;
    auto stress=[&](const Mat& A,const Mat& B,int i,int j){
        R z;
        FOR(k){
            z=z+s(k)*A[i][k]*B[j][k];
            if(i==j)FOR(l)z=z-s(i)*s(k)*s(l)*A[k][l]*B[k][l]/4;
        }
        return z;
    };
    FOR(i)FOR(j){
        R z=F[i][j];
        FOR(k)FOR(l)z=z+parity(i,j,k,l)*s(k)*s(l)*G[k][l]/2;
        eq(z,"dual square");
        eq(stress(F,F,i,j)-stress(G,G,i,j),"dual stress");
        eq(stress(F,G,i,j)+stress(G,F,i,j),"mixed stress");
    }
    stage("duality");
}
void tensorProduct(){
    R I=var(0),r0=var(3),r1=var(4),t0=var(5),t1=var(6);
    R hr=var(7),ht=var(8);
    Block Id{1,0,0,1},X1{0,1,1,0},X2{0,-I,I,0},X3{1,0,0,-1};
    Block coupling=r0*Id+I*(r1*X2+t1*X1+t0*X3);
    // u,v are independent angular columns. w=G d_theta u, y=G d_theta v
    // are free two-vectors. Compare all components after Pauli substitution.
    auto col=[](int j)->Pair{return {var(j),var(j+1)};};
    Pair U=col(10),V=col(12),W=col(14),Y=col(16);
    Block P=t0*X1-t1*X3+(hr+ht)*Id;
    Pair RU=R(-1)*Id* ((I*P-r1*Id)*V) - (-r0*Id)*U - X2*Y;
    Pair RV=(r1*Id+I*P)*U-(r0*Id)*V;
    for(int k=0;k<2;k++)RV[k]=RV[k]+(X2*W)[k];
    for(int n:{1,-1}){
        Pair zn=U-(-n*I*X2)*V,zo=U-(n*I*X2)*V;
        Pair dz=RU-(-n*I*X2)*RV,dt=W-(-n*I*X2)*Y;
        Pair diff0=dz-(n*I*Id)*dt-(-n*(hr+ht)*X2)*zn-(n==1?coupling:adj(coupling))*zo;
        for(const auto& z:diff0){
            R out,temp,rel=I*I+1;
            fmpz_mpoly_divrem(fmpz_mpoly_q_numref(temp.v),fmpz_mpoly_q_numref(out.v),
                  fmpz_mpoly_q_numref(z.v),fmpz_mpoly_q_numref(rel.v),ctx);
            eq(out,"tensor-product identity");
        }
    }
    stage("operator_Pauli_free_jets");
}
using grproof::Arb;
Arb hull(int a,int b){return grproof::hull(Arb(a),Arb(b));}
void geometry(){
    grproof::Precision bits(256);
    int count=0;
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int l=0;l<4;l++){
    Arb x=hull(84+i,85+i)/400,c=hull(404+2*j,406+2*j)/400,a=hull(80+l,81+l)/400;
    Arb d=1+x+c,h=1/(1+x+x*x+c*d+a*a),q=h*x*c*d-a*a,M=h*(1+x)*(x+c)*(1+c)/2;
    Arb r=1+(c-1)*hull(-1,101)/100,xx=hull(0,1);
    Arb b=M*M-q*(1-h*a*a),k=sqrt(b*b+4*h*a*a*q*q),e=2*q/(k+b);
    Arb P=r*r-e*a*a,Z=a*a*(e+xx),R2=r*r+a*a*xx;
    for(const auto& z:{q,b,k,e,P,Z,k*P*Z,R2,q/(R2*R2),M*r-q}){
        if(!(z>0))throw std::runtime_error("block positivity "+std::to_string(count)+" "+z.str());
        count++;
    }
    }
    std::cout << "Arb_256_strict_bounds " << count << std::endl;
}
int main(){
    fmpz_mpoly_ctx_init(ctx,178,ORD_LEX);
    formal();
    fmpz_mpoly_ctx_clear(ctx);
    fmpz_mpoly_ctx_init(ctx,21,ORD_LEX);
    stressRotation();
    tensorProduct();
    chart();
    fmpz_mpoly_ctx_clear(ctx);
    geometry();
    std::cout<<"FLINT "<<flint_version<<" identities "<<checks<<" negative_controls "<<controls
             <<"\nRADIATION PASS\n";
    flint_cleanup_master();
}
