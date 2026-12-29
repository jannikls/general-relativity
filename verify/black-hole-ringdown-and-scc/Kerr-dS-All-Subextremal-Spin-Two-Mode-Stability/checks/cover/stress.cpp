// Separate geometric and Starobinsky tests, using the same real ball wrapper as check.cpp.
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
constexpr slong prec=256;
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
R hull(const R&a,const R&b){R z;arb_union(z.v,a.v,b.v,prec);return z;}
R cell(int i,int n){return hull(R(i)/n,R(i+1)/n);}
struct C{
    R x,y;
    explicit C(R a,R b=0):x(a),y(b){}
};
C operator+(const C&a,const C&b){return C(a.x+b.x,a.y+b.y);}
C operator-(const C&a,const C&b){return C(a.x-b.x,a.y-b.y);}
C operator*(const C&a,const C&b){return C(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);}
template<class T>T sq(const T& a){return a*a;}
void geometry(){
    int ultra=0,slow=0;
    double m1=1e6,m2=1e6,m3=1e6;
    for(int i=0;i<256;i++)for(int j=0;j<256;j++){
        R x=cell(i,256),y=cell(j,256),d=1+(1+x)*y;
        R D=d+(1+x+x*x)*y*y,W=(D+sqroot(D*D+4*x*d*y*y))/2;
        R a2=x*d/W,M=(1+x)*(1+x*y)*(1+y)/(2*W),X=1+a2*y*y/W;
        R old=64*M*sq(d/W)*sq(sq(X)),fresh=16*M*sq(sq(X))*X;
        R event=(d+y)/W,cosmo=(1+d)/W;
        require(old.pos()&&fresh.pos(),"geometry");
        m1=std::min(m1,old.lower_double());m2=std::min(m2,fresh.lower_double());
        for(R p : {event,cosmo})for(R q : {event,cosmo}){
            R corner=64*M*p*q/(X*X*X);
            require(corner.pos(),"corner");
            m3=std::min(m3,corner.lower_double());
        }
        ultra+=(a2-M*M).pos();slow+=(M*M-a2).pos();
    }
    require(ultra>0&&slow>0,"spin coverage");
    std::cout<<"geometry=65536 corners=262144 ultra_boxes="<<ultra<<" below_boxes="<<slow
             <<" lower_scaled="<<m1<<","<<m2<<","<<m3<<"\n";
}
void ts(bool wide){
    double lo=1e6;
    R all=hull(-1,1),unit=hull(0,1),r=all*R(9)/2;
    C j(all/4,unit/4);
    C k(all/(wide?1:100),unit/(wide?1:100));
    for(int i=0;i<128;i++)for(int q=0;q<64;q++)for(int h=0;h<8;h++){
        R s=cell(i,128)*51/100,v=cell(q,64)*102/100,b=cell(h,8)*72/1000;
        R s2=s*s,s4=s2*s2,s6=s4*s2;
        C G=C(1)+C(s*r)*k+C(s2*unit)*sq(k),L=C((1+b)*v)-C(s)*k;
        C P=G*(G+C(2*(1-b)*s2))+C(12*b*s4);
        C D=sq(P)+C(8*s*s2)*k*L*G*(C(5)*G+C(6*(1-b)*s2))
              +C(96)*G*(C(s6)*sq(k)-C(b*s4)*sq(L))
              +C(144*s6)*k*L*(k*L-C(2*b*s));
        C radial=D+C(144*s4*s4)*sq(j);
        require((radial.x-R(1)/4).pos(),"TS box failed");
        lo=std::min(lo,radial.x.lower_double());
    }
    std::cout<<"TS_boxes=65536 normalized_real_lower="<<lo<<"\n";
}
void zeros(){
    for(int ell=2;ell<=128;ell++){
        R D=R(ell-1)*ell*(ell+1)*(ell+2),g=R(ell)* (ell+1)-2;
        R S=sq(g*(g+2));
        require(arb_equal(S.v,sq(D).v),"angular");
        R t=D/12;
        require(arb_is_zero((S-144*sq(t)).v),"static root");
        require((S-144*sq(t-R(1)/1024)).pos()&&(144*sq(t+R(1)/1024)-S).pos(),"flanks");
    }
    // Rank-one m=0 branch, |j-2i| <= 1/10, a/M <= 1/10000, alpha <= 10^-6.
    R b=hull(0,R(1)/1000000),p=R(21)/100000;
    R H=(1+b)*(4*p+p*p),e=12*b+4*b*b;
    require((6-e-2*H).pos(),"angular cut");
    R t=e+H+p*p+2*b,z=hull(-1,1);
    C g=C(4)+C(t*z,t*z),k(p*z,p*z),l=C(0)-k;
    C P=g*(g+C(2*(1-b)))+C(12*b);
    C D=sq(P)+C(8)*k*l*g*(C(5)*g+C(6*(1-b)))+C(96)*g*(sq(k)-C(b)*sq(l))
            +C(144)*k*l*(k*l-C(2*b));
    require((R(4)-sq(D.x-576)-sq(D.y)).pos(),"Rouche");
    std::cout<<"exact_static_zeros=127 flanks=254 rotating_Rouche_error_lt=2\n";
}
int main(int argc,char**argv){
    try{
        flint_set_num_threads(1);
        std::cout<<std::setprecision(13)<<"bits="<<prec<<"\n";
        if(argc==2&&std::string(argv[1])=="widen"){ts(true);return 2;}
        geometry();ts(false);zeros();
        std::cout<<"PASS\n";
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";flint_cleanup();return 1;}
    flint_cleanup();return 0;
}
