// Second flux certificate. The frequency is on either the circle of
// radius q or the segment x=x0, 0<=y<=q. Evaluate imaginary parts
// divided by XY before taking enclosures, including X=0 or Y=0.
#include "balls.hpp"
#include <algorithm>
namespace shear {
B square(const B& x) {B y;arb_sqr(y.t,x.t,prec);return y;}
const B K=B(1331)/1536, q=B(11)/1000, x0=B(54)/10000;
B product;
struct P {
    B a,b;
    P(B u,B v=0):a(u),b(v){}
    P(long u):a(u),b(0){}
};
P operator+(P z,P y){return P(z.a+y.a,z.b+y.b);}
P operator-(P z,P y){return P(z.a-y.a,z.b-y.b);}
P operator*(P z,P y){return P(z.a*y.a-product*z.b*y.b,z.a*y.b+z.b*y.a);}
P operator/(P z,P y){
    B den=square(y.a)+product*square(y.b);
    return z*P(y.a/den,(0-y.b)/den);
}
struct Cell{
    B r,u,d,w,b,c,k,t,A,Adot;
    Cell(B lo,B hi,B loghi){
        r=span(lo,hi);
        // Use the center and the exact derivatives for the radial widths.
        B u0=K*sq(r-1)/(r*r*r),d0=2*K*(r-1)/(r*r*r);
        B m=(lo+hi)/2,dr=span(lo-m,hi-m);
        u=K*sq(m-1)/(m*m*m)+dr*(d0-u0)/r;
        d=2*K*(m-1)/(m*m*m)+dr*2*K*(3-2*r)/sq(sq(r));
        k=root(1-2*u);
        w=u/(1-2*u);
        b=d*(1+4*w)-6*w*u;
        c=d*(1+2*w-sq(w)/2)-6*w*u;
        B loga=loghi-span(0,hi-lo)*w/r;
        t=sq(r*expBall(0-loga));
        Jet D(d,2*K*(3-2*r)/(r*r*r)), W(w,(d-u)/sq(1-2*u)), X(k,(u-d)/k);
        Jet a=X*4*D*W*W*(W-1)*(2*W+1)/(D*(2*W+1)*(2*W+1)+W*(1-4*W));
        A=a.v;Adot=a.g;
    }
};
long leaves[2]={},radial=0;int depth[2]={};
bool good(const Cell& v,B s,int mode){
    B k=v.k,w=v.w,d=v.d,b=v.b,c=v.c;
    B X=v.t*(mode?sq(x0):sq(q)*s),Y=v.t*sq(q)*(mode?s:1-s);
    product=X*Y;
    P p(X-Y,2),g=p+w,D=(p+b)*(p+c)+4*w*p;
    P t=2*k*(1-w)*w/g;
    P T=1+p/4-2*d*w*(c+p*(1-w)-p*w*(p+b)/16)/D;
    P V=4+2*d*w*(3/g+(1-w)*(p-w)/(g*g))+2*d*t*t*(w*c+5*w*p-p*(p+b))/D;
    P U=0-2*d*w*t*(3*p+c+p*(p+b-2*w)/4)/D;
    P f=v.A/g;
    P fd=(v.Adot-f*((d-v.u)/sq(1-2*v.u)+2*(1-w)*p))/g;
    P a=V+2*U*f-T*f*f+k*((3-w)*f+fd),h=U-T*f;
    B L=a.a-Y*a.b,R=T.a+Y*T.b;
    return L>0 && R>0 && L*R>(X+Y)*Y*square(h.b);
}
int limit=24;
bool visit(const Cell& v,B lo,B hi,int mode,int dep,int tries){
    if(good(v,span(lo,hi),mode)){
        leaves[mode]++;depth[mode]=std::max(depth[mode],dep);return true;
    }
    if(dep>=tries)return false;
    B m=(lo+hi)/2;
    return visit(v,lo,m,mode,dep+1,tries)&&visit(v,m,hi,mode,dep+1,tries);
}
B layer(B lo,B hi,B loga,int dep){
    Cell v(lo,hi,loga);
    B L=v.b+v.c+4*v.w, bc=v.b*v.c;
    B discr=sq(L)-4*bc;
    B Q1=(L+root(discr))/2;
    B Q2=bc/Q1;
    // Q2 is the low pole, of either sign. Keep all of it left of
    // the vertical line. Only real positive poles require this.
    if(Q1>0 && absolute(Q2)<sq(x0)*v.t && v.w>sq(q)*v.t &&
        visit(v,0,1,0,0,7+dep)&&visit(v,0,1,1,0,7+dep)){
        radial++;
        return loga-(hi-lo)*v.w/v.r;
    }
    check(dep<limit,"sheared flux");
    B m=(lo+hi)/2;
    return layer(lo,m,layer(m,hi,loga,dep+1),dep+1);
}
void prove(){
    printf("FLINT %s  Arb bits %ld\n",flint_version,prec);
    B L,al=root(1-2*K*sq(1-B(1)/5)/5);
    arb_log(L.t,al.t,prec);
    const int n=1024;
    for(int i=5*n;i>29*n/8;i--){
        L=layer(B(i-1)/n,B(i)/n,L,0);
    }
    printf("on 29/8 <= r <= 5, %ld radial cells, |low pole| < Re cutoff\n",radial);
    printf("arc |Lambda| = ");arb_printn(q.t,12,0);printf(" checks=%ld depth<=%d PASS\n",leaves[0],depth[0]);
    printf("line Re Lambda = ");arb_printn(x0.t,12,0);printf(" checks=%ld depth<=%d PASS\n",leaves[1],depth[1]);
    puts("shear PASS");
}
}
int main(){shear::prove();flint_cleanup();return 0;}
