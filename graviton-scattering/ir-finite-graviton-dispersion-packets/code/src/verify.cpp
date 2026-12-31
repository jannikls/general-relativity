// FLINT Arb. One thread, no OpenMP. All inequalities are strict ball comparisons.
#include <flint/arb.h>
#include <flint/flint.h>
#include <cstdio>
#include <cstdlib>
#include <string>
using std::string;
static slong P;
struct R {
    arb_t v;
    R(slong a=0) {arb_init(v); arb_set_si(v,a);}
    R(const R& a) {arb_init(v); arb_set(v,a.v);}
    R& operator=(const R& a) {arb_set(v,a.v); return *this;}
    ~R(){arb_clear(v);}
};
#define BIN(op,fn) R operator op(const R&x,const R&y){R t;fn(t.v,x.v,y.v,P);return t;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
R powi(const R&x,ulong n){R t;arb_pow_ui(t.v,x.v,n,P);return t;}
R root(const R&x,ulong n){R t;arb_root_ui(t.v,x.v,n,P);return t;}
R ln(const R&x){R t;arb_log(t.v,x.v,P);return t;}
void test(bool b,const string& name){if(!b){fprintf(stderr,"FAIL %s\n",name.c_str());exit(1);}}
void pos(const R&x,const string& name){test(arb_is_positive(x.v),name);}
void zero(const R&x,const string& name){test(arb_contains_zero(x.v),name);}
void report(const string&name,const R&x){
    test(arb_is_finite(x.v) && (arb_is_zero(x.v) || arb_rel_accuracy_bits(x.v)>=100),name);
    char *s=arb_get_str(x.v,P==256?51:112,0);
    printf("%s\t%s\n",name.c_str(),s);flint_free(s);
}
// Integral p^(2k+1) (1-p/h)^4 dp on [0,h].
R mu(int k,const R& h){
    R r=24*powi(h,2*k+2);
    for(int i=2;i<=6;++i) r=r/(2*k+i);
    return r;
}
// Q = 2F1(h0-J,J+h0+1;1;z), z=p^2/y.
R K(int j,int h0,const R&y,const R&h){
    R c=1,r;
    for(int k=0;k<=j-h0;++k){
        r=r+c*(mu(k,h)-mu(k+1,h)/(2*y));
        c=c*(h0-j+k)*(j+h0+1+k)/(y*(k+1)*(k+1));
    }
    return r;
}
// Hankel scaling limit. Absolute term ratios past k=180 are below 1/2 here.
R hankel(const R& b,const R& h){
    R c=1,r;
    for(int k=0;k<180;k++){
        r=r+c*mu(k,h);
        c=c*(0-b*b)/(4*(k+1)*(k+1));
    }
    pos(2*181*181-powi(b*h,2),"Hankel ratio");
    R err=2*c*mu(180,h);
    arb_add_error(r.v,err.v);
    return r;
}
// Negative moment weights w/d^4. Split at J=32; each Hurwitz term
// majorizes subsequent terms with ratio <= 4*(85/4)/(32+1/2)^2 < 1/10.
R spin_sum(bool opp){
    int step=opp?1:2, mult=opp?1:2;
    R s;
    for(int j=opp?5:2;j<32;j+=step){
        s=s+R(mult*(2*j+1))/powi(j*(j+1)-(opp?21:0),4);
    }
    R shift=R(65)/(2*step),alpha=R(opp?85:1)/4,coef=R(2*mult)/powi(step,7);
    pos(65*65-160*alpha,"geometric majorant");
    for(int k=0;k<=108;++k){
        R z,ex=7+2*k;
        arb_hurwitz_zeta(z.v,ex.v,shift.v,P);
        R term=z*coef;
        pos(term,"Hurwitz term");
        s=s+term;
        if(k==108){
            R err=term/9;
            arb_add_error(s.v,err.v);
        }
        coef=coef*alpha*(k+4)/((k+1)*step*step);
    }
    return s;
}
int main(int argc,char**argv){
    if(argc!=2) return 2;
    P=std::atoi(argv[1]); if(P!=256 && P!=512)return 2;
    flint_set_num_threads(1);
    printf("# bits=%ld flint=%s threads=1\n",long(P),FLINT_VERSION);
    R h=R(1)/2,a=mu(0,h),b=mu(1,h),c=mu(2,h),f=mu(3,h),A=a-b/2,C=b-c/2,loss=a/32;
    zero(a-R(1)/120,"area");zero(b-R(1)/4480,"second");zero(c-b/18,"fourth");
    pos(38*C-A,"switch");pos(A-C-loss,"slope");pos(C-f/2,"cubic cost");
    pos(R(1)/2-38*mu(3,h)/(9*mu(2,h))*8/7,"first pair ratio");
    zero(K(4,4,1,h)-A,"J4");
    zero(K(5,4,1,h)-A+10*C,"J5");
    zero(K(0,0,1,h)-A,"J0");
    report("a",a);report("b",b);report("c",c);report("f",f);report("A",A);report("C",C);
    R wide=K(64,0,1,h),narrow=K(64,0,1,h/16);
    pos(wide,"wide");pos(narrow-wide,"finite negative");
    report("K64_wide",wide);report("K64_narrow",narrow);report("K64_difference",wide-narrow);
    R dH=hankel(120,h)-hankel(120,h/16);pos(0-dH,"impact negative");report("H120_difference",dH);
    R S0=spin_sum(false),S4=spin_sum(true),S=S0+S4;
    report("S_equal",S0);report("S_opposite",S4);report("S",S);pos(S*powi(6,5)-9,"dual range");
    R Z;arb_zeta_ui(Z.v,3,P);report("typeII_B",2*Z);report("heterotic_B",1+2*Z);
    report("bosonic_sub_B",3+2*Z);
    R g=R(1)/100,V=16/g,xc=9*V/5;
    report("cap_Xmax",xc); report("cap_alpha3",2*root(xc,2));
    report("cap_Bmax",V*(R(11)/4+root(S*powi(9,4),5)/4));
    report("cap_M4_factor",root(R(576)/5,10));
    for(int k : {8,12,16,20,24,32,48,64}){
        R e=R(1)/powi(2,k),L=ln(1/e),d=f*(1-powi(e,8))/2,eta=128*e/g;
        R U=(L+eta)/(A-loss-d),B=(L+eta)/(A-C-loss);
        R U0=L/(A-d),B0=L/(A-C);
        string p="k"+std::to_string(k)+"_";
        report(p+"log",L);report(p+"d",d);report(p+"eta",eta);
        report(p+"X",U);report(p+"alpha3",2*root(U,2));report(p+"B",B);
        report(p+"budget0_X",U0);report(p+"budget0_B",B0);
        pos(B-U,"ordered");
        if(k==16) {
            report("scale_factor",root(4*U,8));
            for(int i=0;i<3;i++){
                string st=string("point")+std::to_string(i);
                R X=i==2?1:0,Bs=2*Z+(i==2?3:i);
                report(st+"_vertical_ratio", Bs*(A-C-loss)/(L+eta-(C-d)*X));
                report(st+"_tip_distance",root(powi(1-root(X/U,2),2)+powi(1-Bs/U,2),2));
                report(st+"_lower_slack",Bs-X);
            }
        }
    }
    for(int i=0;i<=100;++i){
        R q=R(i)/100,x=9*q/5;
        R l=9*(1-root(powi(1-q,4),5))/4;
        R u=R(11)/4+root(S*powi(9*(1-q),4),5)/4;
        pos(u-l,"cap slice");
        string p="cap"+std::to_string(i)+"_";
        report(p+"lo",V*l);report(p+"hi",V*u);
        if(i<100){
            R t=root(S/(9*(1-q)),5);
            pos(6*t-1,"t threshold");
            zero(u-(R(11)/4+9*t/5+S/(20*powi(t,4))-t*x),"support identity");
        }
    }
    puts("# PASS");
    return 0;
}
