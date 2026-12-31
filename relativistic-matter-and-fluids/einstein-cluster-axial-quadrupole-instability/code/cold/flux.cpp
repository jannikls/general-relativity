// 640-bit Arb and Acb.  The included source supplies RAII arithmetic wrappers.
#include "balls.hpp"
#include <algorithm>
#include <vector>

namespace bound {
const B K=B(1331)/1536, radius=B(169)/1000, line=B(27)/1000;
struct Profile {
    B r,u,d,w,b,c,alpha;
    Profile(B r,B lapse):r(r),alpha(lapse){
        u=K*sq(r-1)/(r*r*r);
        d=2*K*(r-1)/(r*r*r);
        w=u/(1-2*u);
        b=d*(1+4*w)-6*w*u;
        c=d*(1+2*w-sq(w)/2)-6*w*u;
    }
};
// Chebyshev divided differences, times three in the Bernstein basis.
constexpr int coeff[6][5] = {
  {0,0,0,0,0},{3,3,3,3,3},{-12,-9,-6,-3,0},
  {27,9,-1,-3,3},{-48,12,8,-12,0},{75,-75,55,-15,3}
};
using Vec = std::vector<Jet>;
Vec operator+(Vec a, const Vec& b) {
    if(a.size()<b.size())a.resize(b.size(),0);
    for(size_t i=0;i<b.size();i++)a[i]=a[i]+b[i];
    return a;
}
Vec operator*(const Vec& a, const Vec& b) {
    Vec c(a.size()+b.size()-1,0);
    for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++) c[i+j]=c[i+j]+a[i]*b[j];
    return c;
}
Vec coefficients(Profile pr) {
    B dr=pr.r;
    Jet u(pr.u,(pr.d-pr.u)/dr),d(pr.d,2*K*(3-2*dr)/sq(sq(dr)));
    Jet k2=1-2*u,w=u/k2,b=d*(1+4*w)-6*w*u,c=d*(1+2*w-w*w/2)-6*w*u;
    B rad=sq(radius*dr/pr.alpha);
    Jet R(rad,2*(1-pr.w)*rad/dr);
    Jet t=2*(1-w)*w;
    Vec a{1,Jet(B(1)/4)}, g{w,1}, g2=g*g, delta{b*c,b+c+4*w,1};
    Vec T0{0-2*d*w*c,0-2*d*w*(1-w-w*b/16),d*w*w/8};
    Vec Q=a*delta+T0;
    Vec V0{(4+2*d*(2+w))*w*w,(8+2*d*(4-w))*w,4};
    Vec P=V0*delta+Vec{2*d*k2*t*t*w*c,2*d*k2*t*t*(5*w-b),0-2*d*k2*t*t};
    // H/k, avoiding a root in the differentiation.
    Vec H{0-2*d*w*t*c,0-2*d*w*t*(3+(b-2*w)/4),0-d*w*t/2};
    Vec J=P*a+T0*V0+Vec{0,d*d*k2*w*w*w*(1-w)*(1-w)*(w+4)*(w+4)};
    Vec f(6,0), powers(10,1);
    for(int i=1;i<=9;i++) powers[i]=powers[i-1]*R;
    auto sum=[&](const Vec& l,const Vec& r,int extra,Jet factor){
        for(int i=0;i<int(l.size());i++)for(int j=0;j<int(r.size());j++){
            int n=std::abs(i+extra-j);
            check(n<6 && i+j<=9,"Chebyshev degree");
            if(n)f[n]=f[n]+factor*l[i]*r[j]*powers[i+j];
        }
    };
    sum(J,g2*delta,0,1);
    sum(P,Q*g2,1,1);
    sum(H*g,H*g,0,0-k2);
    Vec result(5,0);
    for(int i=1;i<=5;i++) for(int j=0;j<5;j++) result[j]=result[j]+coeff[i][j]*f[i];
    return result;
}
long arcs=0, lines=0;
int adepth=0,ldepth=0;
B logrange(B lo,B hi,B start) {
    B r=span(lo,hi);Profile profile(r,1);
    return start-span(0,hi-lo)*profile.w/r;
}
B logstep(B lo,B hi,B start) {
    B m=(lo+hi)/2, h=(hi-lo)/2,r=span(lo,hi);
    Profile pm(m,1),p(r,1);
    // f=w/r.  Symmetric integration: int f = 2h f(m) + h^3 f''(I)/3.
    Jet R(r,1),u(p.u,(p.d-p.u)/r),d(p.d,2*K*(3-2*r)/sq(sq(r)));
    Jet fp=((d-u)/((1-2*u)*(1-2*u))-u/(1-2*u))/(R*R);
    return start-2*h*pm.w/m-h*h*h*fp.g/3;
}
B arc(B lo,B hi,B start,int depth) {
    B m=(lo+hi)/2;
    Profile p(span(lo,hi),expBall(logrange(lo,hi,start)));
    B center=logstep(m,hi,start);
    auto v=coefficients(Profile(m,expBall(center))), box=coefficients(p);
    bool ok=sq(radius*p.r/p.alpha)>p.w && p.u<B(13)/100 && p.d<B(26)/100;
    for(int j=0;j<5;j++) ok=ok&&(v[j].v>absolute(box[j].g)*(hi-lo)/2);
    if(ok){
        arcs++; adepth=std::max(adepth,depth);
        return logstep(lo,hi,start);
    }
    check(depth<22,"arc positivity");
    return arc(lo,m,arc(m,hi,start,depth+1),depth+1);
}
bool pass(Profile v,B y){
    B k=root(1-2*v.u),w=v.w,d=v.d,b=v.b,c=v.c;
    Z a=Z(line,y)*v.r/v.alpha,p=a*a,g=p+w,delta=(p+b)*(p+c)+4*w*p;
    if(acb_contains_zero(g.z)||acb_contains_zero(delta.z)) return false;
    Z t=2*k*(1-w)*w/g;
    Z T=1+p/4-2*d*w*(c+p*(1-w)-p*w*(p+b)/16)/delta;
    Z V=4+2*d*w*(3/g+(1-w)*(p-w)/(g*g))+2*d*t*t*(w*c+5*w*p-p*(p+b))/delta;
    Z U=0-2*d*w*t*(3*p+c+p*(p+b-2*w)/4)/delta;
    B r=(a*V).re(),s=(T/a).re();
    return r>0 && s>0 && r*s>sq(U.im());
}
void vertical5(B lo,B hi,B start,B ll,B hh,int dep){
    if(pass(Profile(span(lo,hi),expBall(logrange(lo,hi,start))),span(ll,hh))){
        lines++;ldepth=std::max(ldepth,dep);return;
    }
    check(dep<42,"vertical positivity");
    if(hi-lo>10*(hh-ll)){
        B m=(lo+hi)/2;
        vertical5(lo,m,logstep(m,hi,start),ll,hh,dep+1);
        vertical5(m,hi,start,ll,hh,dep+1);
    }else{
        B m=(ll+hh)/2;
        vertical5(lo,hi,start,ll,m,dep+1);
        vertical5(lo,hi,start,m,hh,dep+1);
    }
}
void prove(){
    printf("FLINT %s  Arb bits %ld\n",flint_version,prec);
    const int n=4096;
    B L; B a5=root(1-2*K*sq(1-B(1)/5)/5);
    arb_log(L.t,a5.t,prec);
    for(int i=n;i>=1;--i){
        B lo=1+4*B(i-1)/n,hi=1+4*B(i)/n;
        L=arc(lo,hi,L,0);
    }
    printf("arc |Lambda| = ");arb_printn(radius.t,12,0);printf(" cells=%ld depth<=%d PASS\n",arcs,adepth);
    printf("alpha(1) ");arb_printn(expBall(L).t,15,0);puts("");
    check(expBall(L)>B(72)/100 && expBall(L)<B(73)/100,"lapse");
    arb_log(L.t,a5.t,prec);
    for(int i=128;i>=1;--i){
        B lo=1+B(i-1)/32,hi=1+B(i)/32;
        vertical5(lo,hi,L,0,radius,0);
        L=logstep(lo,hi,L);
    }
    printf("vertical Re Lambda = ");arb_printn(line.t,12,0);printf(" cells=%ld depth<=%d PASS\n",lines,ldepth);
    puts("flux PASS");
}
}
int main(){bound::prove();flint_cleanup();return 0;}
