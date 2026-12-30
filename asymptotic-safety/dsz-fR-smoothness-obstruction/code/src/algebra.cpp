// Second exact check by unisolvent rational evaluation, independent of SymPy.
#include <flint/fmpq.h>
#include <flint/arb.h>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace std;
void test(bool u){if(!u)throw runtime_error("identity failure");}
struct Q{
    fmpq_t a;
    Q(long k=0){fmpq_init(a);fmpq_set_si(a,k,1);}
    Q(const Q& v):Q(){fmpq_set(a,v.a);}
    Q& operator=(const Q& v){fmpq_set(a,v.a);return *this;}
    ~Q(){fmpq_clear(a);}
};
Q operator+(Q a,const Q& b){fmpq_add(a.a,a.a,b.a);return a;}
Q operator-(Q a,const Q& b){fmpq_sub(a.a,a.a,b.a);return a;}
Q operator-(Q a){fmpq_neg(a.a,a.a);return a;}
Q operator*(Q a,const Q& b){fmpq_mul(a.a,a.a,b.a);return a;}
Q operator/(Q a,const Q& b){test(!fmpq_is_zero(b.a));fmpq_div(a.a,a.a,b.a);return a;}
bool operator==(const Q& a,const Q& b){return fmpq_equal(a.a,b.a);}
Q sq(Q a){return a*a;}
Q N(Q r,Q h,Q p,Q q){
    Q alpha=Q(-1)/2,beta=Q(1)/6;
    Q A=(6*alpha+1)*r-6,D=(6*beta-1)*r-6;
    Q t1=-5*A*((18*sq(alpha)+9*alpha-2)*sq(r)-18*(8*alpha+1)*r+126)/6912;
    Q t2=-5*A*((3*alpha+2)*r-3)*((6*alpha-1)*r-6)/6912;
    Q l=-D*(beta*(6*beta-1)*sq(r)+(10-48*beta)*r+42)/2304;
    Q m=-D*(beta*(54*sq(beta)-3*beta-1)*sq(r)*r+(270*sq(beta)+42*beta-35)*sq(r)
        -39*(18*beta+1)*r+378)/4608;
    Q c4=(beta*r-1)*sq(D)*((9*beta+5)*r-9)/4608;
    Q T=3*h-(3*alpha*r+r-3)*p;
    Q S=sq(3*beta*r+r-3)*q+(3-(3*beta+2)*r)*p+2*h;
    test(t1==5*(r+3)*(63+r*(27-r))/1728);
    test(2*r*t2==5*r*(r+3)*(6-r)*(2*r+3)/1728);
    test(l==(21+r)/192&&m==(756-r*(312+41*r))/1536);
    test(2*r*c4==r*(r-6)*(13*r-18)/768);
    test(T==3*h+(3+r/2)*p&&S==2*h+(3-5*r/2)*p+9*sq(r-2)*q/4);
    return l*p+m*q-S*(4*h-2*r*p-(t1*p-2*r*t2*q)/T);
}
void identities(){
    for(int i=1;i<=8;i++)N(i,1,1,1);
    Q a=Q(18)/13;
    for(int i=1;i<=8;i++)for(int j=1;j<=8;j++){
        Q h=i,p=j;
        Q den=13824*h*(h+p)-63*(3*h+13*p);
        Q plus=7*p*(13*h+18*p)+768*h*(2*sq(h)-5*h*p-3*sq(p));
        Q q0=2*(plus-3072*h*sq(h))/den;
        test(N(0,h,p,q0)==0);
        test(!(N(0,h,p,2*plus/den)==0));
        for(int k=1;k<=4;k++){
            Q q=k;
            Q E=(46328*h*q/2535-400489*h*p/3510+14837*sq(p)/2535-2468992*p*q/32955+456000*sq(q)/28561)
                /(16*p+13*h)+256*(13*h-9*p)*(72*q-39*p+169*h)/7605;
            test(E==N(a,h,p,q)*768/(13*a*(a-6)));
        }
    }
    for(int i=1;i<=16;i++){
        Q r=2+Q(i)/17,D=9*sq(r-2)/4,q=(17*r/6-1)/D;
        Q W=5*(r+3)*(r*(6-r)*(2*r+3)*q-63-r*(27-r))/1728;
        Q b=D*W/(r*(6-r)*(13*r-18)/768*((7+(r+6)*q)/2));
        Q pol=0;
        for(int x:{-410,-4660,29519,25350,-224640,-133056,1058832,-816480})pol=pol*r+x;
        test((b-1)*r*(6-r)*(13*r-18)*(223*sq(r)-564*r+684)==pol);
    }
}
int main(int argc,char** argv){
    try{
        test(argc==2);int bits=stoi(argv[1]);test(bits==256||bits==512);
        flint_set_num_threads(1);
        identities();
        arb_t t;arb_init(t);arb_const_pi(t,bits);
        arb_mul(t,t,t,bits);arb_div_ui(t,t,20000,bits);arb_mul_ui(t,t,2000,bits);
        arb_t one;arb_init(one);arb_one(one);test(arb_lt(t,one));arb_clear(t);arb_clear(one);
        cout<<"precision "<<bits<<"\ncoefficients 8 residue 256 origin 64 mutations 64 crossover 16\nverified"<<endl;
    }catch(exception& e){cerr<<e.what()<<endl;return 1;}
    flint_cleanup();
}
