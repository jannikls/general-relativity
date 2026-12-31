// Q(r,z,a,H,M,Q,P,b,w), with Q,P electric and magnetic numerators.
// Test on the open BL chart. Pull back to the starred chart before extending.
#include <flint/flint.h>
#include <flint/fmpz_mpoly_q.h>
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
Rat dx(const Rat& f,int i){return (i==1||i==2)?diff(f,i-1):Rat();}
int count_checks=0;
void eq(const Rat& v,const Rat& w,const char* name){
    if(!(v-w).zero()) throw std::runtime_error(name);
    ++count_checks;
}
int sign(std::array<int,4> p){
    int s=1;
    for(int i=0;i<4;i++) for(int j=0;j<i;j++){
        if(p[i]==p[j])return 0;
        if(p[i]<p[j])s=-s;
    }
    return s;
}
using Vec=std::array<Rat,4>;
using Mat=std::array<Vec,4>;
#define FOR(i) for(int i=0;i<4;++i)
void audit(){
    Rat r=var(0),z=var(1),a=var(2),H=var(3),M=var(4),Q=var(5),P=var(6);
    Rat b=var(7),w=var(8);
    Rat R=r*r+a*a*z*z,A=r*r+a*a,S=1-z*z,X=1+H*a*a,Y=1+H*a*a*z*z;
    Rat D=A*(1-H*r*r)-2*M*r+Q*Q+P*P;
    Vec L={1,0,0,-a*S/X},K={-a,0,0,A/X},U={A,0,0,a*X},V={a*S,0,0,X};
    Mat g,gi;
    FOR(i)FOR(j){
        g[i][j]=(-D*L[i]*L[j]+Y*S*K[i]*K[j])/R;
        gi[i][j]=(-U[i]*U[j]/D+V[i]*V[j]/(Y*S))/R;
    }
    g[1][1]=R/D;g[2][2]=R/(S*Y);
    gi[1][1]=D/R;gi[2][2]=S*Y/R;
    eq((g[0][0]*g[3][3]-g[0][3]*g[3][0])*g[1][1]*g[2][2],-R*R/(X*X),"det");
    FOR(i)FOR(j){
        Rat t;
        FOR(k)t=t+g[i][k]*gi[k][j];
        eq(t,int(i==j),"inverse");
    }
    auto potential=[&](Rat q,Rat p){
        Vec c;
        FOR(i)c[i]=(-q*r*L[i]-p*z*K[i])/R;
        return c;
    };
    Vec pot=potential(Q,P),dual=potential(-P,Q);
    Mat F,up;
    FOR(i)FOR(j)F[i][j]=dx(pot[j],i)-dx(pot[i],j);
    FOR(i)FOR(j)FOR(k)FOR(l)
        up[i][j]=up[i][j]+gi[i][k]*gi[j][l]*F[k][l];
    FOR(i)FOR(j){
        Rat star;
        FOR(k)FOR(l)star=star-R*sign({i,j,k,l})*up[k][l]/(2*X);
        eq(star,dx(dual[j],i)-dx(dual[i],j),"Hodge sign or dual potential");
        Rat C=(r*r-a*a*z*z)/(R*R),B=2*a*r*z/(R*R);
        eq(F[i][j],(Q*C-P*B)*((i==1)*L[j]-(j==1)*L[i])
                 -(Q*B+P*C)*((i==2)*K[j]-(j==2)*K[i]),"principal forms");
    }
    FOR(i){
        Rat J;
        FOR(j)J=J+dx(R*up[j][i]/X,j);
        eq(J,0,"Maxwell");
    }
    // dt_BL=dt_* - b A dr/D, dphi_BL=dphi_*+w dt_* - b a Xi dr/D.
    // Radial term Q r b dr/D drops before subtracting the monopole.
    Mat jac{},invjac{},pulled{},pulledInv{};
    FOR(i)jac[i][i]=invjac[i][i]=1;
    jac[0][1]=-b*A/D;jac[3][1]=-b*a*X/D;jac[3][0]=w;
    invjac[0][1]=b*A/D;invjac[3][1]=b*(a*X-w*A)/D;invjac[3][0]=-w;
    FOR(i)FOR(j)FOR(k)FOR(l){
        pulled[i][j]=pulled[i][j]+g[k][l]*jac[k][i]*jac[l][j];
        pulledInv[i][j]=pulledInv[i][j]+gi[k][l]*invjac[i][k]*invjac[j][l];
    }
    Vec Ls=L,Ks=K;
    Ls[0]=L[0]+w*L[3]; Ks[0]=K[0]+w*K[3];
    FOR(i)FOR(j){
        Rat aij,form=(-D*Ls[i]*Ls[j]+Y*S*Ks[i]*Ks[j])/R
                      +b*((i==1)*Ls[j]+(j==1)*Ls[i])
                      +(i==1&&j==1)*R*(1-b*b)/D+(i==2&&j==2)*R/(S*Y);
        FOR(k)aij=aij+jac[i][k]*invjac[k][j];
        eq(aij,int(i==j),"chart inverse");
        eq(pulled[i][j],form,"regular metric");
    }
    eq(R*pulledInv[0][0],-A*A*(1-b*b)/D+a*a*S/Y,"time conormal");
    eq(R*pulledInv[1][1],D,"radial conormal");
    eq(R*pulledInv[0][1],b*A,"future exits");
    eq(R*pulledInv[1][3],b*(a*X-w*A),"rotating shift");
    for(const auto& charges : {std::pair{Q,P},std::pair{-P,Q}}){
        auto [q,p]=charges;
        Vec c=potential(q,p);
        eq(-b*(A*c[0]+a*X*c[3])/D,q*r*b/D,"radial");
        eq(c[3]+p*z/X,S*(q*r*a-p*z*a*a)/(X*R),"axis");
        Vec reg={c[0]+w*c[3],0,0,c[3]+p*z/X};
        Rat raisedR,raisedZ;
        FOR(i){
            raisedR=raisedR+pulledInv[1][i]*reg[i];
            raisedZ=raisedZ+pulledInv[2][i]*reg[i];
        }
        eq(R*raisedR,b*(-q*r+(a*X-w*A)*p*z/X),"radial current of relative potential");
        eq(raisedZ,0,"polar current of relative potential");
        FOR(i)FOR(j){
            Rat t;
            FOR(k)FOR(l)t=t+jac[k][i]*jac[l][j]*(dx(c[l],k)-dx(c[k],l));
            eq(dx(reg[j],i)-dx(reg[i],j)-p/X*((i==2&&j==3)-(j==2&&i==3)),t,"split pullback");
        }
    }
    // Curvature directly from all connection coefficients, in (t,r,z,phi).
    std::array<Mat,4> dg,christ;
    FOR(i)FOR(j)FOR(k)dg[i][j][k]=dx(g[j][k],i);
    FOR(i)FOR(j)FOR(k)FOR(l)
        christ[i][j][k]=christ[i][j][k]+gi[i][l]*(dg[j][k][l]+dg[k][j][l]-dg[l][j][k])/2;
    Rat norm;
    FOR(i)FOR(j)norm=norm+F[i][j]*up[i][j];
    FOR(i)FOR(j){
        Rat ric,T=-g[i][j]*norm/4;
        FOR(k){
            ric=ric+dx(christ[k][i][j],k)-dx(christ[k][i][k],j);
            FOR(l){
                ric=ric+christ[k][k][l]*christ[l][i][j]-christ[k][j][l]*christ[l][i][k];
                T=T+F[i][k]*gi[k][l]*F[j][l];
            }
        }
        eq(ric,3*H*g[i][j]+2*T,"Einstein");
    }
    // Sensitivity checks: these expressions must not vanish identically.
    if((pot[3]+P*z).zero() || (pot[3]+P*z/X).zero() ||
       (F[1][0]-(dx(dual[0],1))).zero() || diff(P/X,2).zero() ||
       (D-A*(1-H*r*r)+2*M*r-Q*Q).zero())throw std::runtime_error("degenerate control");
    std::cout<<"field=Q(r,z,a,H,M,Q,P,b,w) FLINT="<<flint_version<<"\n"
             <<"det=1 inverse=16 Hodge=16 principal_forms=16 div_F=4 "
             <<"radial=2 axis=2 split_pullbacks=32 Einstein=16\n"
             <<"chart_inverse=16 regular_metric=16 conormals_shift=4 potential_currents=4\n"
             <<"identities="<<count_checks<<" nonzero_controls=5 PASS\n";
}
int main(){
    fmpz_mpoly_ctx_init(ctx,9,ORD_LEX);
    audit();
    fmpz_mpoly_ctx_clear(ctx);
    flint_cleanup();
    return count_checks==145?0:1;
}
