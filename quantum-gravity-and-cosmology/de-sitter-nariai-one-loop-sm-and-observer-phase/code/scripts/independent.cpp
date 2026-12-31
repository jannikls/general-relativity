// Standalone spectral-zeta evaluation, no package code or numbers are read.
// Entirely serial. Independent bounds and derivations are given in the accompanying article.
#include <flint/arb.h>
#include <flint/arb_poly.h>
#include <flint/acb.h>
#include <iostream>
#include <map>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
static long prec;
void require(bool ok, const string& msg){ if(!ok) throw runtime_error(msg); }
struct R {
    arb_t v;
    R(long i=0){arb_init(v); arb_set_si(v,i);}
    R(const R& b){arb_init(v); arb_set(v,b.v);}
    R& operator=(const R& b){arb_set(v,b.v);return *this;}
    ~R(){arb_clear(v);}
    string str(int n=75)const{char* p=arb_get_str(v,n,0); string s(p);flint_free(p);return s;}
    void widen(R e){arb_add_error(v,e.v);}
};
#define BIN(op,fn) R operator op(const R& a,const R& b){R r;fn(r.v,a.v,b.v,prec);return r;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
bool operator<(const R&a,const R&b){return arb_lt(a.v,b.v);}
R absr(R a){arb_abs(a.v,a.v);return a;}
R logR(R a){arb_log(a.v,a.v,prec);return a;}
R expR(R a){arb_exp(a.v,a.v,prec);return a;}
R root(R a){arb_sqrt(a.v,a.v,prec);return a;}
R powr(R a,int k){if(k<0)return R(1)/powr(a,-k);arb_pow_ui(a.v,a.v,k,prec);return a;}
R fac(int k){R r;arb_fac_ui(r.v,k,prec);return r;}
R pi(){R r;arb_const_pi(r.v,prec);return r;}
R B(int k,R a){R r;arb_bernoulli_poly_ui(r.v,k,a.v,prec);return r;}
R hz(int s,R x){R r;arb_hurwitz_zeta(r.v,R(s).v,x.v,prec);return r;}
R psi(R x){arb_digamma(x.v,x.v,prec);return x;}
struct Jet{R z,d;};
Jet operator+(Jet a,Jet b){return {a.z+b.z,a.d+b.d};}
Jet operator*(R a,Jet b){return {a*b.z,a*b.d};}
Jet scale(Jet a,R c){return {a.z,a.d-a.z*logR(c)};}
Jet hzjet(int p,R x){
    arb_poly_t u,h;
    arb_poly_init(u);arb_poly_init(h);
    arb_poly_set_coeff_si(u,0,-p);arb_poly_set_coeff_si(u,1,2);
    arb_poly_zeta_series(h,u,x.v,0,2,prec);
    Jet r;arb_poly_get_coeff_arb(r.z.v,h,0);arb_poly_get_coeff_arb(r.d.v,h,1);
    arb_poly_clear(u);arb_poly_clear(h);return r;
}
// Sum x^p (x^2+c)^(-s) for x>=first/2, by direct binomial differentiation.
// Cache the Hurwitz factors on the few distinct half-lattices.
struct Grid {
    map<pair<int,int>,R> cache;
    R H(int s,int first){
        auto key=make_pair(s,first);
        if(!cache.count(key))cache[key]=hz(s,R(first)/2);
        return cache.at(key);
    }
    Jet row(int p,int first,R c){
        const R X=R(first)/2,q=absr(c)/(X*X);
        require(q<R(1)/3,"binomial ratio");
        Jet j=hzjet(p,X);R factor(1);
        for(int k=1;k<=168;k++){
            factor=factor*(0-c);
            int t=2*k-p;
            if(t==1){
                j.z=j.z+factor/(2*k);
                j.d=j.d+factor*((p==3?R(1)/2:R(0))-psi(X))/k;
            }else j.d=j.d+factor*H(t,first)/k;
        }
        j.d.widen(powr(q,169)*powr(X,p)*(1+X/(338-p-1))/(169*(1-q)));
        return j;
    }
    // Finite part at s=0 of sum x/(x^2+c)^(s+j), j>=1.
    R shifted(int j,int first,R c){
        R X=R(first)/2,q=absr(c)/(X*X),f=1;
        R value=j==1?0-psi(X):H(2*j-1,first);
        for(int k=1;k<=48;k++){
            f=f*(0-c)*(j+k-1)/k;
            value=value+f*H(2*(j+k)-1,first);
        }
        require(q*j<R(1)/2,"tail contraction");
        value.widen(2*absr(f)*H(2*(j+48)-1,first)*q*j);
        return value;
    }
    // Split a square lattice into a rectangle with short x, and an infinite strip.
    Jet lattice(int start,R c,int cut,int P){
        int a=(start%2?1:2),first=start+2*cut,m=2*P;
        R X=R(first)/2;
        Jet rect{};
        for(int i=start;i<first;i+=2){
            R x=R(i)/2;
            for(int j=start;j<first+2*cut+8;j+=2){
                R y=R(j)/2;
                rect=rect+Jet{x*y,0-x*y*logR(x*x+y*y+c)};
            }
            rect=rect+x*row(1,first+2*cut+8,x*x+c);
        }
        // Euler-Maclaurin in y at fixed x. The integral is meromorphic.
        Jet l=row(1,first,c), integral=row(3,first,c)+c*l;
        Jet strip={0-integral.z/2,0-(integral.z+integral.d)/2};
        strip=strip+(0-B(2,R(a)/2)/2)*l;
        for(int j=1;j<P;j++){
            R coeff=B(2*j+2,R(a)/2)*(j%2?1:-1)/((2*j+2)*j);
            if(j==1)strip.z=strip.z+coeff/2;
            strip.d=strip.d+coeff*shifted(j,first,c);
        }
        // Omitted rows of the shifted grid, y < start/2.
        for(int i=a;i<start;i+=2){
            R y=R(i)/2;
            strip=strip+(0-y)*row(1,first,y*y+c);
        }
        R bound=4/powr(2*pi(),m)*2*(fac(m-1)+m*fac(m-2))*pi()/2
                 *powr(1-absr(c)/(X*X),1-P)*powr(X,3-m)*(1+X/(m-4));
        cout<<"EM strip "<<start<<" X="<<X.str(6)<<" P="<<P<<" error "<<bound.str(6)<<endl;
        strip.d.widen(bound);
        return rect+strip;
    }
    Jet tower(int start,R c,R cube,R linear,R unit){
        int first=start+16;
        Jet r=cube*row(3,first,c)+linear*row(1,first,c);
        for(int i=start;i<first;i+=2){
            R x=R(i)/2,w=x*(cube*x*x+linear);
            r=r+Jet{w,0-w*logR(x*x+c)};
        }
        return scale(r,unit);
    }
};
// Watson expansion on t=exp(-i*pi/4)u for B(1/4+i*y,1/2)/sqrt(pi).
// Unlike a log-Gamma expansion this approximates the quotient itself.
R observer(){
    int H=prec==256?512:600, J=32,K=56;
    R p=pi(), h0=H+R(1)/2, y0=root(h0*h0-R(5)/2)/2;
    // n=0,1 contribute 2/3 and 3/2 before the subtraction.
    R out=R(2)/3+R(3)/2-4;
    for(int n=2;n<H;n++){
        R L=n*(n+1),y=root(L-R(9)/4)/2;
        acb_t z,w;acb_init(z);acb_init(w);
        acb_set_arb_arb(z,(R(1)/4).v,y.v);
        acb_set_arb_arb(w,(R(3)/4).v,y.v);
        acb_gamma(z,z,prec);acb_rgamma(w,w,prec);acb_mul(z,z,w,prec);
        R q;acb_abs(q.v,z,prec);acb_clear(z);acb_clear(w);
        out=out+(2*n+1)*(L-2)*q*q/(2*L)-2;
    }
    vector<R>D(J),F(J),a(J),sq(2*J-1),coef(K+1);
    R rising=1,r=R(1)/4096, b=R(5)/2, sup=0;
    for(int i=0;i<J;i++){
        D[i]=1/(powr(4,i)*fac(2*i+1));
        if(i==0)F[i]=1;
        else {
            for(int j=1;j<=i;j++)F[i]=F[i]-(2*i-j)*D[j]*F[i-j]/(2*i);
            rising=rising*(4*i-3)*(4*i-1)/4;
        }
        a[i]=F[i]*rising*(i%2?-1:1);
        sup=sup+absr(a[i])*powr(4*r/(1-b*r),i);
    }
    require(sup<2,"Watson polynomial");
    for(int i=0;i<J;i++)for(int j=0;j<J;j++)sq[i+j]=sq[i+j]+a[i]*a[j];
    // h/y times P(1/y^2)^2.
    for(int i=0;i<=K && i<int(sq.size());i++){
        R term=2*powr(4,i)*sq[i];
        for(int j=i;j<=K;j++){
            coef[j]=coef[j]+term;
            term=term*b*(2*j+1)/(2*(j-i+1));
        }
    }
    // multiply by (1 - 2x/(1-x/4)).
    R prev=0;
    for(int i=1;i<=K;i++){
        prev=prev/4+coef[i-1];
        out=out+(coef[i]-2*prev)*hz(2*i,h0);
    }
    R delta=8*rising*(4*J+1)*(4*J+3)/4/powr(root(2)*y0,2*J);
    R e1=3*delta*(2*sup+delta)*(1+h0/(2*J-1));
    R e2=12*hz(2*K+2,h0)/powr(r,K+1)/(1-1/(r*h0*h0));
    cout<<"Watson H="<<H<<" J="<<J<<" K="<<K<<" sup="<<sup.str(8)
        <<" summed remainders "<<e1.str(7)<<" "<<e2.str(7)<<endl;
    out.widen(e1+e2);
    return p*out;
}
void evaluate(){
    Grid work;
    map<string,Jet> z;
    int L=prec==256?48:56, P=prec==256?44:52;
    const R p=pi(),s=R(1)/3, two=2;
    // Lattice coordinates are half-integers for bosons, integers for spinors.
    z["N.g"]=8*work.lattice(5,R(-5)/2,L,P)+Jet{-17,17*logR(2)};
    z["N.h"]=4*work.lattice(1,R(1)/6,L,P);
    z["N.v"]=8*work.lattice(3,R(-1)/2,L,P);
    z["N.f"]=16*work.lattice(2,0,L,P);
    auto sphere=[&](int k,int spin,int shift){
        // SO(5) highest weight. Shift added to the rough eigenvalue in unit radius.
        R dim=R(2*spin+1)/3, a=spin+R(1)/2;
        return work.tower(2*k+3,shift-spin-R(9)/4,dim,0-dim*a*a,s);
    };
    z["S.g"]=sphere(2,2,2)+R(-1)*sphere(2,1,-3);
    z["S.v"]=sphere(1,1,3)+R(-1)*sphere(1,0,0);
    z["S.h"]=sphere(0,0,2);
    z["S.f"]=work.tower(4,0,4*s,-4*s,s);
    // Keep the exceptional CP2 ghost pair separate from the TT tower.
    z["C.g"]=work.tower(8,-1,2,-18,2*s)+Jet{-20,20*logR(2)};
    z["C.h"]=work.tower(2,0,1,0,2*s);
    z["C.v"]=work.tower(5,R(-1)/4,2,R(-9)/2,2*s);
    map<string,R> output,finite,alpha;
    for(auto& [key,t]:z){
        output[key+".z0"]=t.z;output[key+".zp"]=t.d;
        bool sphere4=key[0]=='S',product=key[0]=='N';
        int k=sphere4?10:(product?6:8), ck=sphere4?5:0;
        R V=powr(p,2)*(sphere4?24:product?16:18);
        R g=sphere4?R(3)/(10*p):product?1/(9*p):9/(16*p);
        R Bvol=sphere4?128*powr(p,6)/3:product?64*powr(p,4):root(3)*powr(p,5)/3;
        R A=t.z,C=t.d/2;
        switch(key[2]){
            case 'g': A=A+1-2*k-ck; C=C+logR(powr(2*s,ck)/(two*powr(g,k)*Bvol*Bvol))/2;break;
            case 'v': A=A-2; C=C-logR(2*p*V)/2;break;
            case 'f': A=A/(-2); C=C/(-2);break;
        }
        output[key+".log"]=C;finite[key]=C;alpha[key]=A;
    }
    auto inv=[&](string field){return 16*finite.at("C."+field)-6*finite.at("S."+field)-9*finite.at("N."+field);};
    for(string f:{"g","v","h"})output["I."+f]=inv(f);
    output["I.gv"]=inv("g")+inv("v");
    R sline=root(3)/2,nline=1/p,pref=nline/sline;
    output["line.product"]=nline;output["line.sphere"]=sline;
    output["line.pref"]=pref;output["line.alternative"]=2/root(3*p);
    for(string f:{"g","v","f","h"})output["ratio."+f]=expR(finite.at("N."+f)-finite.at("S."+f));
    map<string,vector<int>> models={{"G",{1,0,0,0}},{"GV",{1,1,0,0}},{"GV1",{1,1,1,0}},
                                   {"GV3",{1,1,3,0}},{"SM",{1,12,45,4}}};
    map<string,R> powers;
    for(auto& [name,weights]:models){
        R delta=0,change=0;
        for(string X:{"S","N"}){
            R total=0,slope=0;
            for(int j=0;j<4;j++){
                string key=X+"."+string("gvfh")[j];
                total=total+weights[j]*finite.at(key);
                slope=slope+weights[j]*alpha.at(key);
            }
            output[name+"."+X+".log"]=total;
            delta=total-delta;change=slope-change;
        }
        output[name+".ratio"]=expR(delta);
        output[name+".Planck"]=expR(delta-change*logR(3*p)/2);
        output[name+".observer"]=expR(delta)*pref;
        powers[name]=2+change/2;
    }
    powers["increment"]=powers.at("SM")-powers.at("G");
    for(auto& [name,num]:powers)cout<<"POWER "<<name<<" "<<num.str()<<endl;
    R ring=observer(),trace=0-3*p/2,ws=0-4*p;
    output["observer.ring"]=ring;output["observer.S4"]=ws;
    output["observer.dipole"]=trace;output["observer.inclDipole"]=ring+trace;
    output["observer.backRing"]=(ring-ws)/2;output["observer.backInclDipole"]=(ring-ws+trace)/2;
    output["observer.smeared"]=p*2/3;output["observer.Boltzmann"]=2*p*(root(3)-1);
    output["shell.minusSlope"]=p*(1+R(1)/6-R(1)/2);
    cout<<"VW A36a "<<work.tower(7,R(-9)/4,2,R(-25)/2,1).d.str()<<endl;
    cout<<"VW A36b "<<work.tower(7,R(-25)/4,2,R(-9)/2,1).d.str()<<endl;
    cout<<"VW A51 "<<scale(R(1)/2*(z.at("N.g")+Jet{17,0-17*logR(2)}),4).d.str()<<endl;
    require(output.size()==79,"count");
    for(auto& [name,val]:output){
        R radius;arb_get_rad_arb(radius.v,val.v);
        require(arb_is_finite(val.v) && radius<powr(10,-50),name+" interval "+val.str());
        cout<<"INDEPENDENT "<<name<<" "<<val.str()<<endl;
    }
    cout<<"DONE "<<output.size()<<endl;
}
int main(int argc,char** argv){
    require(argc==2,"pass precision");prec=stoi(argv[1]);
    require(prec==256||prec==512,"precision");
    flint_set_num_threads(1);
    cout<<"FLINT "<<flint_version<<" prec "<<prec<<" threads "<<flint_get_num_threads()<<endl;
    evaluate();flint_cleanup_master();
}
