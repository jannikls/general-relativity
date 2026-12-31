#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <algorithm>
#include <initializer_list>
static slong prec;
static void check(bool b, const char *why){
    if (!b){ std::fprintf(stderr,"FAIL %s\n",why); std::exit(2); }
}
struct R {
    arb_t a;
    R(slong v=0){arb_init(a);arb_set_si(a,v);}
    R(const R& b){arb_init(a);arb_set(a,b.a);}
    R& operator=(const R& b){if(this!=&b)arb_set(a,b.a);return *this;}
    ~R(){arb_clear(a);}
    bool pos()const{return arb_is_positive(a);}
    bool neg()const{return arb_is_negative(a);}
    bool zero()const{return arb_contains_zero(a);}
    void error(const R& x){check(x.pos(),"error bound");arb_add_error(a,x.a);}
};
#define BIN(OP,FN) R operator OP(const R& x,const R& y){R z; FN(z.a,x.a,y.a,prec);return z;}
BIN(+,arb_add)
BIN(-,arb_sub)
BIN(*,arb_mul)
BIN(/,arb_div)
R operator-(const R& x){R z;arb_neg(z.a,x.a);return z;}
R powu(const R& x,ulong j){R z;arb_pow_ui(z.a,x.a,j,prec);return z;}
R sq(const R& x){return powu(x,2);}
R ln(const R& x){R z;arb_log(z.a,x.a,prec);return z;}
R ex(const R& x){R z;arb_exp(z.a,x.a,prec);return z;}
R rt(const R& x){R z;arb_sqrt(z.a,x.a,prec);return z;}
R fac(ulong k){R z;arb_fac_ui(z.a,k,prec);return z;}
R pi(){R z;arb_const_pi(z.a,prec);return z;}
void show(const std::string& k,const R& x){
    check(arb_is_finite(x.a) && arb_rel_accuracy_bits(x.a)>155,k.c_str());
    std::printf("ball %s ",k.c_str());arb_printn(x.a,prec==256?56:90,0);std::puts("");
}
void rounded(const R& x,const char* s,int nd){
    R y; check(arb_set_str(y.a,s,prec)==0,"literal");
    R diff;arb_abs(diff.a,(x-y).a);
    check((R(1)/(2*powu(10,nd))-diff).pos(),"rounding");
}
using poly=std::vector<R>;
poly mul(const poly& a,const poly& b){
    poly v(a.size()+b.size()-1);
    for(size_t j=0;j<a.size();j++)for(size_t k=0;k<b.size();k++)
        v[j+k]=v[j+k]+a[j]*b[k];
    return v;
}
template<class F> R bisect(F f,R lo,R hi){
    check(f(lo).neg() && f(hi).pos(),"oriented isolator");
    for(slong j=0;j<prec-24;j++){
        R m=(lo+hi)/2, v=f(m);
        if(v.pos())hi=m;
        else if(v.neg())lo=m;
        else break;
    }
    check(f(lo).neg()&&f(hi).pos(),"final signs");
    R z;arb_union(z.a,lo.a,hi.a,prec);return z;
}
// Mellin transform of the j,k >= 2 sector in units of Lambda.
void product(){
    constexpr int p=72, cutoff=80;
    R T=R(1)/32, half=R(1)/2;
    poly em(p+1),shift(p+1);
    em[0]=1;shift[0]=1;
    for(int k=1;k<=p;k++){
        R b;arb_bernoulli_ui(b.a,2*k,prec);
        b=b*(R(2)/powu(2,2*k)-1);
        em[k]=(k%2?-1:1)*b/fac(k);
        shift[k]=shift[k-1]*5/(4*k);
    }
    poly H=mul(em,shift);
    for(int k=0;k<=p;k++)
        H[k+1]=H[k+1]-(1+3*(k%2?-1:1))/fac(k);
    poly D=mul(H,H);
    R gamma;arb_const_euler(gamma.a,prec);
    R small=D[2]*(gamma+ln(T))-D[0]/(2*T*T)-D[1]/T;
    for(size_t j=3;j<D.size();j++)small=small+D[j]*powu(T,j-2)/slong(j-2);
    R emAbs;
    for(int j=0;j<=p;j++){
        R v;arb_abs(v.a,em[j].a);
        emAbs=emAbs+v*powu(T,j);
    }
    check((2-emAbs).pos(),"EM polynomial");
    R remainder=4*rt(pi()*powu(2,2*p+1)*fac(2*p+1))*powu(T,p)/powu(2*pi(),2*p);
    R errH=2*remainder+4*powu(2*T,p+1)/fac(p+1)+8*T*powu(T,p+1)/fac(p+1);
    check((powu(10,70)*errH-1).neg(),"EM remainder");
    R errSmall=10*errH/(sq(T)*(p-2));
    small.error(errSmall);
    R tail;
    for(int j=2;j<cutoff;j++)for(int k=j;k<cutoff;k++){
        R z=T*(j*(j+1)+k*(k+1)-2),E;
        arb_hypgeom_gamma_upper(E.a,R(0).a,z.a,0,prec);
        tail=tail+(j==k?1:2)*(2*j+1)*(2*k+1)*E;
    }
    R errTail=2*4000*170*ex(-200);
    tail.error(errTail);
    R d=small+tail;
    check((D[2]-R(581)/45).zero(),"VW Z(0)");
    R vw=d-ln(4)*D[2],phys=2*d+17*ln(2);
    show("MellinSmallError",errSmall);show("MellinTailError",errTail);
    show("D0",D[2]);show("Dprime",d);
    show("VW_A51",vw);show("ProductPhys",phys);
    rounded(vw,"-18.208081215375730953129104108478169",33);
    rounded(phys,"11.164540697019006111293570076028272",33);
}
R P(R n){return powu(n,4)+4*powu(n,3)-6*sq(n)+12*n-3;}
R L(R n){return 3*(1+4*n-sq(n))/(8*n*(3-sq(n)));}
R C(R n){return sq(L(n))*(powu(n,4)/3-2*sq(n)-1)+L(n)*(sq(n)+1);}
R ratio(R n){return sq((1+n)/(1-n));}
R vol(R n){return 64*sq(pi()*L(n))*n*(1-sq(n)/3);}
R X(R n,R p,R q){
    R j=ratio(n);
    return C(n)*sq(sq(j)-1)/(j*(p*j-q)*(q*j-p));
}
R action(R n,R p,R q){
    R j=ratio(n);
    return pi()/2*(sq(p*j-q)+sq(q*j-p))/(sq(j)-1);
}
R heat(R d,R c,R v,int w,int g,int s=4){
    return d/2-(106*c/45-87*v/5+s*(c/90-v/30)+
        w*(7*c/360-v/10)+g*(-13*c/90-2*v/5))/2;
}
void rows(const std::string& id,R d,R c,R v){
    R sm=heat(d,c,v,45,12),bl=heat(d,c,v,48,13);
    check((sm-d/2+37*c/48-161*v/12).zero(),"SM reduction");
    check((bl-d/2+131*c/180-413*v/30).zero(),"BL reduction");
    show(id+"_grav",heat(d,c,v,0,0,0));show(id+"_SMformal",sm);show(id+"_BL",bl);
}
void page(){
    R n=bisect(P,R(1)/4,R(3)/8),j=ratio(n),V=vol(n),v=V/(24*sq(pi()));
    show("nu",n);show("R",j);show("N2",L(n));show("V",V);show("v",v);show("GL_I",-V/(8*pi()));
    check((powu(j,4)-6*sq(j)-16*j+9).zero()&&C(n).zero(),"Page root");
    rounded(v,"0.636896573629",12);
    R h=R(1)/2;
    for(int i:{1,3})for(int k:{1,-1}){
        R a=action(n,i*h,k*h);
        show("flux"+std::to_string(i)+"_"+std::to_string(k),a);
    }
    rounded(action(n,h,h),"0.409962855293619",15);
    rounded(action(n,h,-h),"1.50464918248822955",17);
    R Kprime=3*(1+4*n-sq(n))*(4*powu(n,3)+12*sq(n)-12*n+12)/
        (sq(3-sq(n))*(1-sq(n)));
    R Rp=4*j/(1-sq(n));
    R slopePlus=pi()*Rp/(4*sq(j+1)*Kprime)*4*sq(n)/sq(1+sq(n));
    R slopeMinus=pi()*Rp/(4*sq(j-1)*Kprime);
    show("slopePlus",slopePlus);show("slopeMinus",slopeMinus);
    check(slopePlus.pos()&&slopeMinus.pos(),"initial backreaction");
    auto fold=[](R u){
        R z=0;
        for(int k:{7,-48,324,-32,-1989,2064,-536,-2736,4389,-32,-876,144,-39}) z=z*u+k;
        return z;
    };
    R uf=bisect(fold,h,R(51)/100);
    show("foldNu51",uf);show("foldX51",X(uf,5*h,h));
    for(int sign:{-1,1})for(int m:{1,2,3}){
        R x=R(m)/4;
        auto eq=[=](R u){return sign*(X(u,h,sign*h)-x);};
        R u=sign>0?bisect(eq,n,R(7)/8):bisect(eq,R(1)/128,n);
        check((X(u,h,sign*h)-x).zero(),"inverse flux");
        std::string id=(sign>0?"plus":"minus")+std::to_string(m);
        show(id+"_nu",u);
        show(id+"_delta",action(u,h,sign*h)+(V-vol(u))/(8*pi()*x));
    }
    show("plusCross",X(h,h,h));show("threeCross",X(h,3*h,h));
    check((X(h,h,h)-R(75)/16).zero()&&(X(h,3*h,h)-R(25)/13).zero(),"charge crossing");
    rows("S4",10,2,1);rows("Product",6,4,R(2)/3);rows("Quotient",4,2,R(1)/3);
    rows("CP2",8,3,R(3)/4);rows("Page",4,4,v);
    auto clw=[](R e){
        R a=0;
        for(int k:{6,-67,312,-784,1120,-840,216,0,168,-180,48}) a=a*e+k;
        return -a;
    };
    R e=bisect(clw,R(31)/64,R(1)/2);
    R I=-24*(3*powu(e,6)-24*powu(e,5)+80*powu(e,4)-128*powu(e,3)+82*sq(e)+16*e-32)/
        (powu(e,6)-18*powu(e,4)+48*powu(e,3)-42*sq(e)+12);
    R vc=(7-I/12)/4;
    show("epsCLW",e);show("vCLW",vc);show("VCLW",24*sq(pi())*vc);
    rows("CLW",2,5,vc);
    for(int m:{1,2,3,7}){
        R a=pi()/100,x=a/(m*m);
        check((-2*(1-x*m*m/a)).zero()&&(-2*(1-x*m*m/(2*a))).neg()&&(-2*(1-2*x*m*m/a)).pos(),"KE signs");
        show("threshold_over_alpha"+std::to_string(m),x/a);
    }
}
int main(int argc,char** argv){
    check(argc==2,"bits");prec=std::atoi(argv[1]);check(prec==256||prec==512,"precision");
    std::printf("FLINT %s bits %ld\n",FLINT_VERSION,long(prec));
    product();page();
    for(int z:{1,3,5}){
        R quark=R(z)/2,lepton=3*quark;
        auto ind=[](R c){return sq(c)/2-R(1)/8;};
        R sum=3*(12*ind(quark)+4*ind(lepton));
        show("pureIndex"+std::to_string(z),sum);
        check((sum-(18*z*z-6)).zero(),"index tower");
    }
    flint_cleanup_master();return 0;
}
