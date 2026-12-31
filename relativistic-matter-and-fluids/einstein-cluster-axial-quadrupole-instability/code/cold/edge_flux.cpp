// Real-part multiplier to the right of the essential edge. Relies only
// on Lambda_c >= 0.00358, and on the definition of Lambda_c at each r.
#include "balls.hpp"
#include <algorithm>
namespace edge_test {
const B K=B(1331)/1536, xmin=B(358)/100000,xmax=B(54)/10000,ymax=B(11)/1000;
long core=0,outer=0;
B sqr(B x){B y;arb_sqr(y.t,x.t,prec);return y;}
struct Profile{
    B u,w,d,k,b,c,fac,loga;
    Profile(B lo,B hi,B L){
        B r=span(lo,hi),m=(lo+hi)/2,dr=span(lo-m,hi-m);
        B d0=2*K*(r-1)/(r*r*r),u0=K*sq(r-1)/(r*r*r);
        u=K*sq(m-1)/(m*m*m)+dr*(d0-u0)/r;
        d=2*K*(m-1)/(m*m*m)+dr*2*K*(3-2*r)/sq(sq(r));
        k=root(1-2*u);
        w=u/(1-2*u);
        b=d*(1+4*w)-6*w*u;c=d*(1+2*w-sq(w)/2)-6*w*u;
        fac=r*expBall(span(0,hi-lo)*w/r-L);
        loga=L-(hi-lo)*w/r;
    }
};
bool inner(const Profile& v,B x,B y){
    B k=v.k,w=v.w,d=v.d,b=v.b,c=v.c;
    Z a=Z(x,y)*v.fac,p=a*a,g=p+w,delta=(p+b)*(p+c)+4*w*p;
    if(acb_contains_zero(g.z)||acb_contains_zero(delta.z)) return false;
    Z t=2*k*(1-w)*w/g;
    Z T=1+p/4-2*d*w*(c+p*(1-w)-p*w*(p+b)/16)/delta;
    Z V=4+2*d*w*(3/g+(1-w)*(p-w)/(g*g))+2*d*t*t*(w*c+5*w*p-p*(p+b))/delta;
    Z U=0-2*d*w*t*(3*p+c+p*(p+b-2*w)/4)/delta;
    return T.re()>0&&V.re()>0&&T.re()*V.re()>sqr(U.im());
}
bool test(const Profile& v,B xl,B xh,B yl,B yh,int dep){
    if(inner(v,span(xl,xh),span(yl,yh))){++core;return true;}
    if(dep>=8)return false;
    if(xh-xl>yh-yl){
        B m=(xl+xh)/2;
        return test(v,xl,m,yl,yh,dep+1)&&test(v,m,xh,yl,yh,dep+1);
    }
    B m=(yl+yh)/2;
    return test(v,xl,xh,yl,m,dep+1)&&test(v,xl,xh,m,yh,dep+1);
}
B inside(B lo,B hi,B L,int depth){
    Profile v(lo,hi,L);
    if(test(v,xmin,xmax,0,ymax,0))return v.loga;
    check(depth<26,"inner flux");
    B m=(lo+hi)/2;
    return inside(lo,m,inside(m,hi,L,depth+1),depth+1);
}
B outside(B lo,B hi,B L){
    Profile v(lo,hi,L);
    B k=v.k,w=v.w,d=v.d,b=v.b,c=v.c;
    B g0=b+c+4*w,Q=(g0+root(sq(g0)-4*b*c))/2,q=b*c/Q;
    B X=sq(v.fac*xmin),Y=sq(v.fac*ymax),A=X+q;
    auto numerator=[&](B s){return c-s*(1-w)+s*w*(b-s)/16;};
    B R=2*d*w*numerator(Q)/(Q-q),S=0-2*d*w*numerator(q)/(Q-q);
    check(Q>Y && Q>q,"high factor");
    B loss=absolute(R)/(Q-Y);
    if(S>0) loss=loss+S/(4*X);
    else{
        check(A>0,"negative residue branch");
        B hi;
        // For each fixed y, optimize in Y' >= 0 at fixed X' first.
        // On the two branches the unrestricted maximum decreases in X'.
        if(A>4*X)hi=1/(4*root(X)*(root(A)-root(X)));
        else if(A<4*X)hi=1/A;
        else hi=larger(1/A,1/(4*root(X)*(root(A)-root(X))));
        if(A>Y && hi>1/(A-Y))hi=1/(A-Y);
        loss=loss+nonneg(0-S)*hi+nonneg(S)/(4*X);
    }
    B lower=1-Y/4+d*w*w/8-loss;
    Z lam(span(xmin,xmax),span(0,ymax)),p=lam*lam*sq(v.fac),g=p+w;
    Z t=2*k*(1-w)*w/g,n=2*w-p-b,z=1+(p+b)/8,f=k*(1-w)*n/(g*z);
    B r=span(lo,hi),kd=(v.u-d)/k,wd=(d-v.u)/sq(1-2*v.u);
    B bd=2*K*(3-2*r)/(r*r*r)*(1+4*w)+4*d*wd-6*(wd*v.u+w*(d-v.u));
    Z pd=2*p*(1-w);
    Z fd=((kd*(1-w)-k*wd)*n+k*(1-w)*(2*wd-pd-bd))/(g*z)-f*((pd+wd)/g+(pd+bd)/(8*z));
    Z delta=t+w*f/4;
    Z U=0-(1+p/4)*f-d*delta;
    Z V=4+2*d*w*(3/g+(1-w)*(p-w)/(g*g))+d*(t-f)*delta-(1+p/4)*f*f+k*((3-w)*f+fd);
    if(!(lower>0&&V.re()>0&&lower*V.re()>sqr(U.im()))){
        for(B x:{r,lower,V.re(),U.im(),X,Y,A,S,f.re()}){arb_printn(x.t,10,0);puts("");}
        check(false,"outer flux");
    }
    if(arb_equal_si(lo.t,2))check(f.re()>0,"entry jump");
    if(arb_equal_si(hi.t,5))check(f.re()<2,"exit jump");
    ++outer;
    return v.loga;
}
void prove(){
    printf("FLINT %s  Arb bits %ld\n",flint_version,prec);
    B L,a5=root(1-2*K*sq(1-B(1)/5)/5);
    arb_log(L.t,a5.t,prec);
    const int n=4096;
    for(int i=5*n;i>2*n;i--)L=outside(B(i-1)/n,B(i)/n,L);
    for(int i=2*n;i>n;i--)L=inside(B(i-1)/n,B(i)/n,L,0);
    printf("first region checks=%ld second region cells=%ld\n",core,outer);
    check(expBall(L)>B(72)/100&&expBall(L)<B(73)/100,"lapse");
    puts("edge flux PASS");
}
}
int main(){edge_test::prove();flint_cleanup();return 0;}
