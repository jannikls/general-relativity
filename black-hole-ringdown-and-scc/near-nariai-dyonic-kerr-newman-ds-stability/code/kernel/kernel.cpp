// Reuses the reference background's FLINT rational wrapper. All geometry below uses
// independent Carter jets. Orthonormal frame tests use real optical data.
#include "grproof/v5/assumption_ledger.hpp"
#include <utility>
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
using Cube=std::array<Mat,4>;
int neg=0;
void control(bool test, const char* name){
    if(!test) throw std::runtime_error(name);
    ++neg;
}
void total(const char *label){
    static int prev=0;
    std::cout << label << "=" << count_checks-prev << std::endl;
    prev=count_checks;
}
int s(int i){return i?1:-1;}
Mat star(const Mat& F){
    Mat B;
    FOR(i)FOR(j)FOR(k)FOR(l)
        B[i][j]=B[i][j]-sign({i,j,k,l})*s(k)*s(l)*F[k][l]/2;
    return B;
}
void optics(){
    // Orthogonal moving coframe, E=e01, B=e23, *E=B.
    Mat E; E[0][1]=1;E[1][0]=-1;
    Mat B=star(E); eq(B[2][3],1,"orientation");
    for(int test=0;test<=4;++test){
        Cube C,L,R,N,I;
        for(int a=2;a<=3;++a){
            C[0][0][a]=var(2*a-4); C[1][1][a]=-C[0][0][a];
            C[0][1][a]=var(2*a-3); C[1][0][a]=-C[0][1][a];
        }
        for(int i=0;i<2;++i){
            C[2][i][2]=var(4+2*i);C[3][i][3]=C[2][i][2];
            C[2][i][3]=var(5+2*i);C[3][i][2]=-C[2][i][3];
        }
        // Break exactly one of the four real pairs (kappa or shear for either ray).
        if(test){
            int d=(test%2)?1:-1;
            int k=test<=2?0:2;
            C[k][0][2]=C[k][0][2]+1; C[k][1][2]=C[k][1][2]+d;
            if(k==0){
                C[1][0][2]=C[1][0][2]+d; C[1][1][2]=C[1][1][2]+1;
            }
        }
        Vec w,t,f,h;
        FOR(k){
            for(int i=0;i<2;++i)for(int a=2;a<4;++a){
                for(int j=0;j<2;++j)L[k][i][a]=L[k][i][a]+E[i][j]*s(j)*C[k][j][a];
                L[k][a][i]=-L[k][i][a];
            }
            R[k]=star(L[k]);
            FOR(j){
                w[j]=w[j]+s(k)*L[k][k][j];
                t[j]=t[j]-s(k)*R[k][k][j];
            }
        }
        // f+i h = d log z. U=E-iB.
        f={-w[1]/2,-w[0]/2,-t[3]/2,t[2]/2};
        h={-t[1]/2,-t[0]/2,w[3]/2,-w[2]/2};
        FOR(b){
            Rat u,v;
            FOR(a){
                u=u+2*s(a)*(f[a]*E[a][b]+h[a]*B[a][b]);
                v=v+2*s(a)*(h[a]*E[a][b]-f[a]*B[a][b]);
            }
            eq(w[b],u,"Maxwell real");eq(t[b],v,"Maxwell imaginary");
        }
        FOR(a)FOR(b)FOR(c){
            N[a][b][c]=L[a][b][c]+f[a]*E[b][c]+h[a]*B[b][c];
            I[a][b][c]=-R[a][b][c]+h[a]*E[b][c]-f[a]*B[b][c];
        }
        bool fail=false;
        for(const Cube& A:{N,I}){
            Vec j;
            FOR(b)FOR(a)j[b]=j[b]+s(a)*A[a][a][b]/3;
            FOR(a)FOR(b)FOR(c)if(b<c){
                Rat residual=(2*A[a][b][c]-A[b][c][a]-A[c][a][b])/3
                         -s(a)*((a==b)*j[c]-(a==c)*j[b]);
                if(!test)eq(residual,0,"CKY from optics");
                fail |= !residual.zero();
            }
        }
        if(test)control(fail,"missing null condition undetected");
    }
    total("optics_Maxwell_CKY");
}
Rat dx(const Rat& f,int i){
    if(i==1)return diff(f,0)+var(4)*diff(f,2)+var(6)*diff(f,4);
    if(i==2)return diff(f,1)+var(5)*diff(f,3)+var(7)*diff(f,5);
    return 0;
}
void carter(){
    Rat r=var(0),p=var(1),D=var(2),P=var(3),d=var(4),e=var(5),
        dd=var(6),ee=var(7),S=r*r+p*p;
    Vec T={1,0,0,p*p},Z={1,0,0,-r*r},X={r*r,0,0,1},Y={p*p,0,0,-1};
    Mat g,inv,G,B,H,W,Hup,Wup;
    FOR(i)FOR(j){
        G[i][j]=-D*T[i]*T[j]/S+(i==1&&j==1)*S/D;
        B[i][j]= P*Z[i]*Z[j]/S+(i==2&&j==2)*S/P;
        g[i][j]=G[i][j]+B[i][j];
        inv[i][j]=(-X[i]*X[j]/D+Y[i]*Y[j]/P+(i==1&&j==1)*D+(i==2&&j==2)*P)/S;
        Rat u=(i==1)*T[j]-(j==1)*T[i],v=(i==2)*Z[j]-(j==2)*Z[i];
        H[i][j]=-r*u+p*v;W[i][j]=p*u+r*v;
    }
    FOR(i)FOR(j){
        Rat a;
        FOR(k){
            a=a+g[i][k]*inv[k][j];
            FOR(l){
                Hup[i][j]=Hup[i][j]+inv[i][k]*inv[j][l]*H[k][l];
                Wup[i][j]=Wup[i][j]+inv[i][k]*inv[j][l]*W[k][l];
            }
        }
        eq(a,i==j,"inverse");
    }
    eq((g[0][0]*g[3][3]-g[0][3]*g[3][0])*g[1][1]*g[2][2],-S*S,"volume");
    Cube ch,dg;
    FOR(i)FOR(j)FOR(k)dg[i][j][k]=dx(g[j][k],i);
    FOR(i)FOR(j)FOR(k)FOR(l)
        ch[k][i][j]=ch[k][i][j]+inv[k][l]*(dg[i][l][j]+dg[j][l][i]-dg[l][i][j])/2;
    FOR(i){
        Rat j,b,k;
        FOR(a){
            j=j+dx(S*Hup[a][i],a); b=b+dx(S*Wup[a][i],a);
        }
        eq(j,3*S*(i==0),"primary");eq(b,0,"secondary divergence");
        FOR(a)k=k+Wup[i][a]*W[a][0];
        eq(k,i==3,"K.xi");
        eq(p*Hup[1][i]+r*Hup[2][i],r*p*(i==0),"H.df");
        eq(p*Wup[1][i]+r*Wup[2][i],-(i==3),"W.df");
    }
    FOR(i)FOR(j)FOR(k)if(j<k){
        Rat h=dx(H[j][k],i);
        FOR(l)h=h-ch[l][i][j]*H[l][k]-ch[l][i][k]*H[j][l];
        eq(h,g[i][j]*g[0][k]-g[i][k]*g[0][j],"closed CKY");
    }
    total("Carter_kinematics");
    Rat A=(r*d-p*e-D+P)/(S*S),hr=p*d/(2*S)+r*p*(P-D)/(S*S),
        hp=r*e/(2*S)+r*p*(D-P)/(S*S);
    FOR(i)FOR(j){
        Rat Ric,hess=dx(dx(r*p,i),j);
        FOR(k){
            hess=hess-ch[k][i][j]*dx(r*p,k);
            Ric=Ric+dx(ch[k][i][j],k)-dx(ch[k][i][k],j);
            FOR(l)Ric=Ric+ch[k][k][l]*ch[l][i][j]-ch[k][j][l]*ch[l][i][k];
        }
        eq(hess,hr*G[i][j]+hp*B[i][j],"Hessian rp");
        eq(Ric,(-dd/(2*S)+A)*G[i][j]+(-ee/(2*S)-A)*B[i][j],"arbitrary Ricci");
    }
    total("Ricci_Hessian");
}
void solve(){
    Rat r=var(0),p=var(1),k=var(2),u=var(3),M=var(4),H=var(5),q=var(6),
        n=var(7),a=var(8),b=var(9),S=r*r+p*p,X=1+H*a*a;
    Rat D=k+q-2*M*r+u*r*r-H*r*r*r*r,P=k-u*p*p-H*p*p*p*p;
    auto eig=[&](Rat d,Rat e,int i){
        return -diff(diff(i?e:d,i),i)/(2*S)+(1-2*i)*(r*diff(d,0)-p*diff(e,1)-d+e)/(S*S);
    };
    Rat hr=p*diff(D,0)/(2*S)+r*p*(P-D)/(S*S);
    Rat hp=r*diff(P,1)/(2*S)+r*p*(D-P)/(S*S);
    for(int i:{0,1}){
        Rat t=(2*i-1)*q/(S*S);
        eq(eig(D,P+2*n*p,i),3*H+t,"quartics");
        Rat fix=eig(0,2*M*p*p*p,i);
        Rat cost=2*(i?hp:hr)+2*(hr+hp)+6*H*r*p-2*r*p*t;
        eq(fix,cost,"accelerating tangent");
        control(!(fix-cost-2*r*p*t).zero(),"omitted Maxwell change");
        control(!fix.zero(),"omitted cubic");
    }
    Rat dr=(n+b*M*a*a)/X;
    for(int i:{-1,1}){
        Rat root=i*a;
        eq(-2*root*X*dr+2*n*root+2*b*M*root*root*root,0,"moving tip");
        eq(-2*(1-H*a*a)*root-4*H*root*root*root,-2*root*X,"signed slope");
    }
    eq(2*(1-H*a*a)+4*H*a*a,2*X,"scale");
    eq((n+3*b*M*a*a)-(n+b*M*a*a),2*b*M*a*a,"independent tips");
    control(!(n+3*b*M*a*a-(n+b*M*a*a)).zero(),"degenerate axes");
    // Quotient readout. Use R as independent variable, carry sqrt(X) powers
    // by rescaling the M column and the M-dependent part of the a column.
    Rat R=var(10),v=var(11); // v=M/sqrt(X)
    Rat pa=-4*H*a*R*R/(X*X)+6*H*a*v*R/(X*X)+2*a*(1-H*a*a)/(X*X*X);
    Rat pm=-2*R;
    eq(pa*diff(pm,10)-pm*diff(pa,10),-4*a*(1-H*a*a+2*H*R*R*X)/(X*X*X),"rescaled readout det");
    Rat numerator=(1-H*a*a)*r*r-2*M*r+a*a;
    eq(((r*r+a*a)*(1-H*r*r)-2*M*r+q+H*r*r*r*r-q)/(X*X),numerator/(X*X),"polynomial");
    total("quartics_tips_readout");
}
void gauge(){
    // Arbitrary frame first jet L^i_j, and two independent scalar transport
    // values Rdot, Pdot. Transport of their radial polynomial is subtracted.
    Vec dR={var(0),var(1),var(2),var(3)};
    Rat c=var(4),d=var(5);
    Mat F;F[0][1]=c;F[1][0]=-c;F[2][3]=d;F[3][2]=-d;
    Mat G=star(F);
    for(int x=0;x<4;++x)for(int y=0;y<4;++y){
        Mat h,f,u,g;
        Rat tr,ang;
        FOR(i)FOR(j){
            h[i][j]=(i==y&&j==x)*s(x)+(i==x&&j==y)*s(x);
            f[i][j]=(i==y)*F[x][j]+(j==y)*F[i][x];
            g[i][j]=(i==y)*G[x][j]+(j==y)*G[i][x];
            ang=ang-h[i][j]*s(i)*s(j)*dR[i]*dR[j];
        }
        FOR(i){
            tr=tr+s(i)*h[i][i];
            ang=ang+2*s(i)*dR[i]*(i==y)*dR[x];
        }
        eq(ang,0,"transport gradient norm");
        FOR(i)FOR(j){
            u[i][j]=f[i][j]+tr*F[i][j]/2;
            FOR(k)u[i][j]=u[i][j]-s(k)*(h[i][k]*F[k][j]+h[j][k]*F[i][k]);
        }
        Mat a=star(u);
        Rat re,im;
        FOR(i)FOR(j){
            eq(a[i][j],g[i][j],"natural star");
            re=re+s(i)*s(j)*( (u[i][j]-tr*F[i][j]/2)*F[i][j]+F[i][j]*f[i][j] );
            im=im+s(i)*s(j)*( (u[i][j]-tr*F[i][j]/2)*G[i][j]+F[i][j]*a[i][j] );
        }
        eq(re,0,"natural real scalar");eq(im,0,"natural imaginary scalar");
        if(x==0&&y==0)control(!(star(f)[2][3]-g[2][3]).zero(),"omitted star variation");
    }
    total("simultaneous_gauge");
}
void pairing(){
    // Independent spatial slot contractions are represented by variables.
    // D_t acts on polynomials with divided powers. Test both sides of
    // d/dt((a2 w'+a1 w) psi - a2 w psi') = (P w) psi - w P* psi .
    Rat t=var(0),lambda=var(1),mu=var(2),a2=var(3),a1=var(4),a0=var(5);
    auto D=[](const Rat& u,const Rat& x){return diff(u,0)+x*u;};
    Rat w=1;
    for(int j=0;j<=6;++j){
        Rat p=1;
        for(int i=0;i<=6;++i){
            Rat dw=D(w,lambda),dp=D(p,mu);
            Rat jump=(a2*dw+a1*w)*p-a2*w*dp;
            Rat bulk=(a2*D(dw,lambda)+a1*dw+a0*w)*p-w*(a2*D(dp,mu)-a1*dp+a0*p);
            eq(D(jump,lambda+mu),bulk,"Green identity");
            if(i==1&&j==0)control(!(D(jump+2*a2*w*dp,lambda+mu)-bulk).zero(),"reversed delta prime");
            p=p*t/(i+1);
        }
        w=w*t/(j+1);
    }
    total("Green_pairs");
}
std::string block(){
    using namespace grproof;
    using v5::Ledger;
    Ledger L;
    auto scan=[&](Ledger& rec){
        Arb x=hull(Arb(21),Arb(22))/100,c=hull(Arb(101),Arb(103))/100,a=hull(Arb(20),Arb(21))/100;
        Arb r=hull(Arb(9997),Arb(10303))/10000,d=1+x+c,H=1/(1+x+x*x+c*d+a*a);
        Arb q=x*c*d*H-a*a,M=H*(1+x)*(x+c)*(1+c)/2,X=1+H*a*a;
        Arb Delta=-H*(r-x)*(r-1)*(r-c)*(r+d);
        Arb A=r*r+a*a,det=4*a*(1-H*a*a+2*H*r*r)/(X*X*X*X*sqrt(X));
        // Independent coarse lower bound on |det J| in event units,
        // using a>=1/5, X<51/50, r>99/100 and H>1/4.
        Arb cap=Arb(51)/50, radius=Arb(99)/100;
        Arb margin=(Arb(4)/5)*(2-cap+radius*radius/2)/(cap*cap*cap*cap*sqrt(cap));
        rec.ball("coarse_readout",margin);
        rec.lt("coarse_positive",1,margin);
        rec.lt("r_min",radius,r);
        rec.lt("h_min",Arb(1)/4,H);
        rec.lt("numerator_sq",Arb(7)/100,q);
        rec.lt("M",Arb(2)/5,M);
        rec.lt("spin_scale",0,1-H*a*a);
        rec.lt("Xi",X,Arb(51)/50);
        rec.lt("branch",3*a,r);
        rec.lt("readout_det",Arb(9)/10,det);
        rec.lt("axis_rank",Arb(3)/100,2*M*a*a);
        rec.lt("slope",Arb(39)/100,2*a*X);
        rec.lt("axial_gram",Arb(1),A*A-a*a*abs(Delta));
        rec.lt("charge_flux_sq",Arb(6)/100,q/(X*X));
        rec.lt("inner_separated",x,r);
        rec.lt("neg_root",-d,0);
        rec.reject("zero_spin","undecided inequality no_axis",[&](){
            Ledger bad;bad.lt("no_axis",0,2*M*0);
        });
    };
    scan(L);
    auto first=L.record(nullptr);
    Precision hi(512);
    Ledger other; scan(other);
    auto second=other.record(&L);
    Precision top(1024);
    Ledger last; scan(last);
    return first+"\n"+second+"\n"+last.record(&other);
}
#include "pressure.hpp"
int main(){
    fmpz_mpoly_ctx_init(ctx,12,ORD_LEX);
    optics();carter();solve();gauge();pairing();
    std::cout<<"checks="<<count_checks<<" controls="<<neg<<"\n"<<block()<<"\n";
    fmpz_mpoly_ctx_clear(ctx);
    fmpz_mpoly_ctx_init(ctx,36,ORD_LEX);
    curvatureJet(); jordan::run();
    std::cout<<"final_checks="<<count_checks<<" controls="<<neg<<"\n";
    fmpz_mpoly_ctx_clear(ctx);
    flint_cleanup();
    std::cout<<"KERNEL PASS\n";
}
