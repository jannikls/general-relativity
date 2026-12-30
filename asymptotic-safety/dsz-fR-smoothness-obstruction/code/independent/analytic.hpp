#include <flint/acb.h>
// Crude holomorphic bounds for validating the Jacobian on the whole cube.
// Local polydisks of radius 2^-41. Only a fixed start is varied at each ordinary IVP.
struct Z{
    acb_t t;
    Z(long i=0){acb_init(t);acb_set_si(t,i);}
    Z(A a){acb_init(t);acb_set_arb(t,a.t);}
    Z(const Z& z){acb_init(t);acb_set(t,z.t);}
    ~Z(){acb_clear(t);}
    Z& operator=(const Z& z){acb_set(t,z.t);return *this;}
};
Z operator+(Z a,const Z& b){acb_add(a.t,a.t,b.t,prec);return a;}
Z operator-(Z a,const Z& b){acb_sub(a.t,a.t,b.t,prec);return a;}
Z operator*(Z a,const Z& b){acb_mul(a.t,a.t,b.t,prec);return a;}
Z operator/(Z a,const Z& b){check(!acb_contains_zero(b.t),"complex division");acb_div(a.t,a.t,b.t,prec);return a;}
A absZ(const Z& z){A a;acb_abs(a.t,z.t,prec);return up(a);}
A maxReal(const Z& z){A a;arb_set(a.t,acb_realref(z.t));return up(a);}
Z ball(A b){Z z;acb_add_error_arb(z.t,b.t);return z;}
using CF=Flow<Z>;
array<Z,3> gradient(CF& f,Z r){
    Z B=f.u/f.t-f.L;
    return {((Z(-4)-3*f.u/(f.t*f.t))*f.s+2*B)/f.k,
        (f.l+(2*r+(f.f-f.b*f.u/f.t)/f.t)*f.s+f.c*B)/f.k,f.lam()};
}
A largeR(){return pow2(-41);}
bool strip=false;
A smallR(){return pow2(strip?-73:-87);}
int startPower(int c){return c==1?21:c==2?19:24;}
State analyticDisk(A x,A y,int c){
    Z h=Z(x)+ball(largeR()),p=Z(y)+ball(largeR());
    A d=pow2(1-startPower(c)),rho=pow2(-9);
    Z u=ball(d);
    if(c==3){
        Z R=h;h=(0-6-R)*p/6;
        Z b=(6+R)/2,q=p*(17*R-6)*2/(27*(R-2)*(R-2)),v=b*q+7*p/2;
        Z Q=q+ball(rho),P=p+u*Q,H=h+u*P,r=R+u;
        CF f(r,H,P,Q);
        Z t=v+b*ball(rho)+2*u*Q;
        A ds=d*d+absZ(f.c)*d+absZ(f.D),du=absZ(f.f)*d+absZ(f.g),dt=absZ(b)+2*d;
        A lip=absZ(1/f.k)*(d*(absZ(f.l)*d+absZ(f.m)+(2*d*d+2*absZ(r)*d)*absZ(f.s)+absZ(f.L)*ds)
                       +absZ(1/t)*(du*absZ(f.s)+absZ(f.u)*(ds+dt*absZ(f.s/t))));
        // S for the constant q trial, bounded by its integrated derivative
        A s= d*(absZ(P)/2+absZ(2*r-6)*absZ(q));
        A def=absZ(1/f.k)*(d*(absZ(f.l)*absZ(P)+absZ(f.m)*absZ(q)+absZ(f.L)*s)+absZ(f.u/t)*s);
        check(def+rho*lip<rho&&absZ(Q)+absZ(P)+absZ(H)<12,"movable disk "+str(lip));
        A m=24*smallR()/largeR();return {m,m,m};
    }
    Z R(c==1?A(0):a0());
    CF l(R,h,p,0,c);
    Z F=l.rhs(),g=l.lam(),q;
    if(c==1)q=(0-F)/g;
    else{
        Z b=(0-l.g)*l.D/(l.t*l.k);
        Z delta=g*g-4*b*F;
        check(arb_is_positive(acb_realref(delta.t)),"discriminant");
        acb_sqrt(delta.t,delta.t,prec);
        q=(delta-g)/(2*b);
    }
    CF base(R,h,p,q,c);
    Z lambda=base.lam(),z;
    if(c==2){
        Z ft=5*(144+48*R-3*R*R)/1728;
        Z gt=base.g*(1/R+1/(R+3)-1/(6-R)+2/(2*R+3));
        Z U=ft*p+base.f*q-gt*q;
        Z t=(7*p+(6+R)*q)/2,s=(2*R-6)*q-p/2;
        Z vt=p/192+base.l*q-(312+82*R)*q/1536;
        z=(vt+s*(base.u/base.t-base.L)+base.s*((U-base.u*t/base.t)/base.t-2*p+2*R*q))/(base.k*(1-lambda));
    }
    auto hull=[&](A D,A e){
        Z t=ball(D);
        return CF(R+t,h+t*(p+t*(q/2+t*z/6))+ball(e*D*D/2),
                     p+t*(q+t*z/2)+ball(D*e),q+t*z+ball(e),c);
    };
    CF f=hull(d,rho);
    auto j=gradient(f,R+u);
    A lip=absZ(j[2]-lambda)+d*absZ(j[1])+d*d*absZ(j[0])/2;
    A def=absZ(hull(c==2?128*d:d,0).rhs())/(c==2?128*127:1);
    check(def+rho*lip<rho*(c-maxReal(lambda))&&absZ(h)+absZ(p)+absZ(q)+d*absZ(z)+rho<6,"disk "+str(def)+" "+str(lip));
    // Subtract the central q value, then use Cauchy along the parameter line.
    A displacement=absZ(q-qroot(c==1?A(0):a0(),x,y,c))+d*absZ(z)+rho;
    A dq=up(2*displacement*smallR()/largeR()),dp=up(smallR()+d*dq);
    return {up(smallR()+d*dp),dp,dq};
}
struct ComplexTrack{
    State e;
    ComplexTrack(){e.fill(up(24*smallR()/largeR()));}
    void step(A r,State y,A d){
        State w;for(int i=0;i<3;i++)w[i]=up(3*e[i]);
        for(int it=0;it<10;it++){
            CF f(Z(r),Z(y[0])+ball(w[0]),Z(y[1])+ball(w[1]),Z(y[2])+ball(w[2]));
            auto j=gradient(f,Z(r));
            A mu=maxReal(Z(d)*j[2]),m=up(ex(mu)),psi;
            if(arb_is_zero(mu.t))psi=1;
            else {arb_expm1(psi.t,mu.t,prec);psi=up(psi/mu);}
            A h=norm(d),a=absZ(j[0])*h,b=absZ(j[1])*h;
            A loss=a*(e[0]+h*e[1])+b*e[1],feedback=h*(a*h/2+b);
            check(psi*feedback<1,"complex feedback");
            A Q=max(e[2],up((m*e[2]+psi*loss)/(1-psi*feedback)));
            State v{up(e[0]+h*e[1]+h*h*Q/2),up(e[1]+h*Q),up(m*e[2]+psi*(loss+feedback*Q))};
            bool ok=true;
            for(int i=0;i<3;i++)if(!(v[i]<w[i])){ok=false;w[i]=up(v[i]*2);}
            if(ok){e=v;return;}
        }
        throw runtime_error("complex step "+str(r));
    }
};
