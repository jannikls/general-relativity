// Alternative current computation by interval arithmetic on prescribed dyadic cells.
#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <iostream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <sstream>
#include <algorithm>
#include <vector>

using std::string;
static slong prec;
static void require(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}
struct R {
    arb_t v;
    R(slong a=0) {arb_init(v); arb_set_si(v,a);}
    R(const R& z) {arb_init(v); arb_set(v,z.v);}
    R& operator=(const R& z) {if (&z!=this) arb_set(v,z.v); return *this;}
    ~R() {arb_clear(v);}
    bool pos() const {return arb_is_positive(v) && arb_is_finite(v);}
    R endpoint(bool upper) const {
        require(arb_is_finite(v),"nonfinite endpoint");
        R r;
        if (upper) arb_get_ubound_arf(arb_midref(r.v),v,prec);
        else arb_get_lbound_arf(arb_midref(r.v),v,prec);
        return r;
    }
    R hi() const {return endpoint(true);}
    R lo() const {return endpoint(false);}
    double lower_double() const {R x=lo();return arf_get_d(arb_midref(x.v),ARF_RND_FLOOR);}
};
R operator+(const R&a,const R&b){R z;arb_add(z.v,a.v,b.v,prec);return z;}
R operator-(const R&a,const R&b){R z;arb_sub(z.v,a.v,b.v,prec);return z;}
R operator*(const R&a,const R&b){R z;arb_mul(z.v,a.v,b.v,prec);return z;}
R operator/(const R&a,const R&b){
    require(b.pos(),"nonpositive divisor");
    R z;arb_div(z.v,a.v,b.v,prec);return z;
}
R sqroot(const R&a){require(a.pos(),"root domain");R z;arb_sqrt(z.v,a.v,prec);return z;}
bool operator<(const R&a,const R&b){return arb_lt(a.v,b.v);}
R lower_gain(const R&a){return std::max(R(0),a.lo());} // arguments known nonnegative on physical domain
R cell(int i,int p){
    int n=1<<p;
    R center=R(2*i+1)/(2*n), lo=R(i)/n, hi=R(i+1)/n;
    arb_add_error_2exp_si(center.v,-p-1);
    require(arb_contains(center.v,lo.v)&&arb_contains(center.v,hi.v),"missed endpoint");
    return center;
}
struct Record {
    int piece,depth,a,b,c,kind;
    string id() const {std::ostringstream s; s<<piece<<"/"<<depth<<"/"<<a<<","<<b<<","<<c;return s.str();}
};
struct Minimum {
    double val=std::numeric_limits<double>::infinity();
    string loc;
    void put(const R& x,const Record& p){
        double t=x.lower_double();
        if(t<val){val=t;loc=p.id();}
    }
    void emit(const char* label) const {std::cout <<label<<" "<<std::setprecision(17)<<val<<" at "<<loc<<"\n";}
};
struct Stats {
    int labels[3][3]{}, slope_coeff=0, deepest=0, deep_bend=0, ultra=0, ultra_deep=0, ultra_bend=0;
    int near=0, near_ultra=0, corner=0, corner_bend=0, corner_deep=0,cut=0;
    Minimum left[2],right[2],slopeA,slopeB,direct,coeffT,coeffE;
    void emit() const {
        std::cout<<"prec="<<prec<<" plain/bent per chart";
        for(auto& row: labels) std::cout<<" "<<row[1]<<"/"<<row[2];
        std::cout<<"\ncoeffFallback="<<slope_coeff<<" depth7="<<deepest<<" depth7Bent="<<deep_bend<<" capped="<<cut;
        std::cout<<"\nultraBoxes="<<ultra<<" ultraBent="<<ultra_bend<<" ultraDepth7="<<ultra_deep;
        std::cout<<" near="<<near<<" nearUltra="<<near_ultra<<" corner="<<corner<<" cornerBent="<<corner_bend<<" cornerDepth7="<<corner_deep<<"\n";
        left[0].emit("left1");left[1].emit("left2");right[0].emit("right1");right[1].emit("right2plain");
        slopeA.emit("1-B");slopeB.emit("3(1-t)-B(1+3t+2I)");direct.emit("direct");coeffT.emit("coeffT");coeffE.emit("coeffE");
    }
};
static void prove(const Record& p, Stats& st) {
    const int chart=p.piece/8, n=1<<p.depth;
    int q[]={p.a,p.b,p.c}, k0=0;
    int low[4],high[4];
    R vars[4];
    for(int i=0;i<4;i++){
        if(i==chart+1){low[i]=high[i]=n;vars[i]=1;continue;}
        int ix=q[k0];
        require(ix>=0 && ix<n && (ix>>(p.depth-1))==((p.piece>>k0)&1),"index outside octant");
        low[i]=ix;high[i]=ix+1;vars[i]=cell(ix,p.depth);k0++;
    }
    const R H=vars[0],E=vars[1],S=vars[2],T=vars[3], half=R(1)/2, eps=R(1)/10000;
    const R e=H*E, s=H*S, t=H*T, x=1-e, d=1+(1+x)*s, nS=d+1;
    const R d1=d+s, dx=d+x*s, D=1-x*s, b=1+x*s, j=d1*D;
    const R O=s*E*nS+dx*(1-s)*T, D0=d+(1+x+x*x)*s*s;
    const R w=(D0+sqroot(D0*D0+4*x*d*s*s))/2;
    const R h=x*d/w, al=h*s*s/w, X=1+al, ell=d+(2*h-x)*s*s;
    const R k=(1-t)*(E*(1-s)+2*(1+h)*S)/(1+x)+T*ell/b;
    const R v=t*s/(nS*b)+(1-t)/(d1*(1+x)),u=T*D/b+(1-t)*E/(1+x);
    const R rmax=(2*h*X*S/k*((1-t)/(1+x)+t*s/b)).hi(), r=std::min(half,rmax);
    require(arb_is_nonnegative(r.v),"empty r range");
    const R J=h*((w*X)*(w*X))/(k*k), C=lower_gain(S*nS*J*v*u);
    const R Ebound=(lower_gain(1-t)/((1+x)*s*nS).hi()).lo();
    const R Tbound=(lower_gain(D)/(b*dx*(1-s)).hi()).lo();
    const R g0=(2*d1.lo()*C/(H*O).hi()).lo();
    const R g1=lower_gain(2*d1*S*nS*J*v*std::min(Ebound,Tbound)/H.hi());
    const R gL=std::max(g0,g1),gR=(4*C/D.hi()).lo();
    // Indicators are diagnostic. They never enter proof inequalities.
    bool deep=p.depth==7,bend=p.kind==2;
    const R M2x=(1+x)*b*(1+s);
    bool ultra=M2x*M2x<4*x*d*w;
    bool near=8*high[0]*high[1]<=n*n && 8*low[0]*low[2]>=7*n*n;
    bool corner=low[1]==0 && high[0]==n && high[2]==n;
    st.labels[chart][p.kind]++;st.deepest+=deep;st.deep_bend+=deep&&bend;
    st.ultra+=ultra;st.ultra_deep+=ultra&&deep;st.ultra_bend+=ultra&&bend;
    st.near+=near;st.near_ultra+=near&&ultra;st.corner+=corner;st.corner_bend+=corner&&bend;st.corner_deep+=corner&&deep;
    st.cut+=half<rmax;
    for(int m:{1,2}) {
        R L=m==1? 5-21*al/10-10*r/3 : R(5)/4+3*al/20-10*r/3+10*r*r/63;
        R F=w*L+gL-(dx*(1-s)+3*H*O)/(m*m);
        R G=w*L+gR-(2*j-s*e*nS)/(m*m);
        require(eps<F,"left threshold");
        require(R(105469)/1000000000<F,"reported scaled margin");
        st.left[m-1].put(F,p);
        if(m==1 || !bend) {
            require(eps<G,"plain threshold");st.right[m-1].put(G,p);continue;
        }
        require(t<half && s<R(1) && S.pos() && J.pos() && D.pos(),"bend domain");
        R B=(21*std::max(R(0),(0-G).hi())*j/(160*J*S*S*(1-t))).hi();
        require(arb_is_nonnegative(B.v),"bad slope");
        R I=s*e*nS/(dx*(1-s));
        R c1=1-B,c2=3*(1-t)-B*(1+3*t+2*I);
        require(eps<c1 && eps<c2,"bend slopes");
        st.slopeA.put(c1,p);st.slopeB.put(c2,p);
        R Rhs=S*(4*B+2*B*B), lhs=d1*nS*v;
        R delta=lhs*u-Rhs*(t+I);
        if(delta.pos()){st.direct.put(delta,p);continue;}
        R ttest=lhs*D/b-Rhs*H, etest=lhs*(1-t)/(1+x)-Rhs*s*H*nS/(dx*(1-s));
        require(eps<ttest && eps<etest,"bend coefficient fallback");
        st.coeffT.put(ttest,p);st.coeffE.put(etest,p);
        st.slope_coeff++;
    }
}
int main() {
    flint_set_num_threads(1);
    std::cout << "FLINT " << flint_version << "\n";
    std::vector<Record> rows;
    Record p{};
    while(std::cin>>p.piece>>p.depth>>p.a>>p.b>>p.c>>p.kind){
        require(0<=p.piece && p.piece<24 && p.depth>=1 && p.depth<=7 && (p.kind==1||p.kind==2),"input");
        rows.push_back(p);
    }
    require(std::cin.eof() && rows.size()==107047,"inventory");
    for(slong bits:{128L,192L}){
        prec=bits;
        Stats st;
        for(auto& r:rows) {
            try {prove(r,st);}
            catch(std::exception& e){std::cerr<<"FAIL "<<bits<<" "<<r.id()<<" label="<<r.kind<<" "<<e.what()<<"\n";return 1;}
        }
        st.emit();
    }
    std::cout<<"PASS 107047 leaves at each precision\n";
    flint_cleanup();
}
