// At a synchronous horizon certify the first incompatible recurrence row.
// Bounds are uniform in azimuth via a positive tail polynomial in |m|-2.
#include <grproof/v5/assumption_ledger.hpp>
#include <iostream>

using namespace grproof;
static Arb square(const Arb& x) {
    Arb y;
    arb_sqr(y.v,x.v,precision);
    return y;
}
static Arb dec(int n) { return Arb(n)/100; }
static Arb cell(int n,int span,int i,int count) {
    return dec(n)+dec(span)*hull(Arb(i)/count,Arb(i+1)/count);
}
static void keep(Arb& low, const Arb& v, const char* name) {
    if (!(v>0)) throw std::domain_error(std::string(name)+" "+v.str());
    arb_min(low.v,low.v,lower(v).v,precision);
}
int main() {
    try {
        require(precision==256,"precision");
        const int nx=12, na=12, nd=24;
        Arb obstruction=10, slope=10, collision=10;
        v5::Ledger ledger;
        int boxes=0, rows=0, tails=0;
        for(int i=0;i<nx;i++) for(int l=0;l<na;l++) for(int n=0;n<nd;n++) {
            const Arb x=cell(21,1,i,nx), a=cell(20,1,l,na), delta=cell(0,3,n,nd);
            const Arb c=1+delta,d=1+c+x,H=square(a),h=1/(1+x+square(x)+c*d+H);
            const Arb q=x*(1-h*(1+x+square(x)+H))-H, Q=sqrt(q);
            const Arb M=(1+x)*(1-h*(1+square(x)+H))/2;
            const Arb b=square(M)-q*(1-h*H),k=sqrt(square(b)+4*h*H*square(q));
            const Arb e=2*q*H/(k+b);
            require(b>0&&k>0&&(Q>0)&&(e>0)&&(e<dec(10)),"geometry");
            ++boxes;
            for(int zeta:{1,-1}) {
                const Arb r=(zeta==1?Arb(1):c);
                const Arb A=square(r)+H,O=a*(1+h*H)/A,P=square(r)-e;
                const Arb K=h*(r-x)*(r+d),Kp=h*(2*r+d-x);
                const Arb U=(M*e-q*r)/(Q*P),T=3*M/(2*Q)+3*U;
                const Arb Up=-Q/P-2*r*U/P;
                const Arb g=2*Q*(M*r-q)*O/k,gp=2*Q*M*O/k-2*r*g/P;
                const Arb shift=Q*(M*r-q)*(H+e)*delta*K/(k*P*A);
                require(P>0&&K>0&&(K<A)&&(0<T-U)&&(T-U<dec(175))&&(O>0)&&(abs(shift)<dec(1)),"horizon/collision");
                for(int sign:{-1,1}) for(int j:{0,1,2}) {
                    const Arb L=dec((j==2?227:(j==1?(sign<0?174:245):(sign<0?193:263))));
                    const Arb den=L-sign*(T-U), F=L+sign*U;
                    require(den>0&&F>0,"monotone in L");
                    keep(collision,den-abs(shift),"collision seed");
                    const Arb cost=abs(delta)*K/den;
                    const Arb bound=square(F)-square(T)+square(j*g)-2*K+zeta*delta*(2*Kp-6*r*K/P)-cost*(2*abs(Up)+j*abs(gp));
                    keep(obstruction,bound,"synchronous obstruction");
                    if(boxes==1 && zeta==1 && sign==-1 && j==0) {
                        // Replace C by -C in the lower off-diagonal row of the first jet.
                        const Arb mutant=bound-2*(square(F)-square(T));
                        require(mutant<0,"mutation sign");
                        ledger.reject("lower_row_sign","nonpositive first row",[&] {
                            require(mutant>0,"nonpositive first row");
                        });
                    }
                    ++rows;
                    if(j==2) {
                        keep(slope,2*dec(65)*F+4*square(g)-cost*abs(gp),"tail slope");
                        ++tails;
                    }
                }
            }
        }
        ledger.require("full_cover",boxes==3456 && rows==41472 && tails==13824);
        ledger.ball("boxes",boxes);
        ledger.ball("rows",rows);
        ledger.ball("tails",tails);
        ledger.lt("first_row",dec(50),obstruction);
        ledger.lt("tail_slope",1,slope);
        ledger.lt("collision_seed",dec(50),collision);
        std::cout << ledger.record(nullptr) << "\nROWS PASS\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
