// Second interval reduction. Ordinary derivatives of log P and Riccati
// identities. P data are passed as P^(j)/P with a separate reciprocal.
#include <flint/acb.h>
struct Z {
    acb_t z;
    Z(long i=0){acb_init(z);acb_set_si(z,i);}
    Z(const R& a,const R& b=0){acb_init(z);acb_set_arb_arb(z,a.x,b.x);}
    Z(const Z& other){acb_init(z);acb_set(z,other.z);}
    Z& operator=(const Z& other){acb_set(z,other.z);return *this;}
    ~Z(){acb_clear(z);}
    R re()const{R a;acb_get_real(a.x,z);return a;}
    R im()const{R a;acb_get_imag(a.x,z);return a;}
};
#define CBINARY(op,fn) Z operator op(const Z&a,const Z&b){Z c;fn(c.z,a.z,b.z,prec);return c;}
CBINARY(+,acb_add)
CBINARY(-,acb_sub)
CBINARY(*,acb_mul)
CBINARY(/,acb_div)
R magnitude(const Z& a){R b;acb_abs(b.x,a.z,prec);return b;}
struct Sizes{
    R e1,e3,m,t;
    void cover(const Sizes&s){
        e1=maxupper(e1,s.e1);e3=maxupper(e3,s.e3);m=maxupper(m,s.m);t=maxupper(t,s.t);
    }
    void add(const Sizes&s,R h){
        e1=e1+h*s.e1;e3=e3+h*s.e3;m=maxupper(m,s.m);t=maxupper(t,s.t);
    }
    void report(string key){
        output(key+"1",e1);output(key+"3",e3);output(key+"M",m);output(key+"D",t);
    }
};
template<class T> Sizes measure(T f,T u,T v,T w,T inv,T A,T B,T C,T D,R scale,R m2){
    // u,v,w are f', f'', f'''. A,B,C,D are P^(j)/P.
    T a=B-A*A, b=C-A*B-2*A*a, c=D-A*C-a*B-A*(C-A*B)-2*a*a-2*A*b;
    T J=(f*(A*A-4*a)-4*u*A)/16;
    T J1=(u*(A*A-8*a)+f*(2*A*a-4*b)-4*v*A)/16;
    T J2=(v*(A*A-12*a)+u*(4*A*a-12*b)+f*(2*a*a+2*A*b-4*c)-4*w*A)/16;
    T y=f*J, y1=u*J+f*J1, y2=v*J+2*u*J1+f*J2;
    T r=y*inv, r1=(y1-A*y)*inv, r2=(y2-2*A*y1+(A*A-a)*y)*inv;
    R weight=root(up(magnitude(inv)));
    R z=up(magnitude(f*r2+(u-f*A/2)*r1));
    R e=up(magnitude(J))*weight;
    R M=up(magnitude(r))*scale;
    R corr=e*M/4+weight*scale*(z+scale*up(magnitude(f*r1*r1))/m2)/3;
    return {e,corr,M,up(magnitude(f*r1))*weight*scale*root(scale)};
}
Sizes interior(int beta,bool high){
    const int n=1024,parts=high?28:10;
    Sizes total;
    for(int i=0;i<n;i++){
        R x=span(i,i+1)*(high?3:2)/n;
        R h=high?R(1):x;
        Poly r(1+x,h),X=high?r-Poly(1):Poly(1,1);
        Poly f=X*X*X*(r-Poly(4))/denom(r,beta);
        // Low radial derivatives are taken in z, r=1+x+xz.
        Poly q=(Poly(0)-f)*(Poly(1)+((high?R(1):sq(x))*span(0,1)/2)*(r*f.derivative()))/(r*r);
        if(!high)check(0<q[0],"low sign");
        Sizes cell;
        for(int j=0;j<parts;j++){
            R y=R(j)/parts,z=R(j+1)/parts;
            R a,inv;
            if(high){
                R eps=R(1)/1600;
                a=span(y/(eps+y*q[0]),z/(eps+z*q[0]));
                inv=1/(eps+span(y,z)*q[0]);
                check(0<inv,"real sign");
            }else{
                a=span(y,z)/q[0];inv=a;
            }
            cell.cover(measure(f[0],f[1],2*f[2],6*f[3],inv,q[1]*a,2*q[2]*a,6*q[3]*a,24*q[4]*a,up(h),high?9:256));
        }
        total.add(cell,high?R(3)/n:2*(root(R(2*i+2)/n)-root(R(2*i)/n)));
    }
    return total;
}
// Taylor coefficients for f and f/r^2, ff'/r on the lower semicircle.
using C6=array<Z,6>;
C6 divide(C6 a,const C6& b){
    for(int j=0;j<6;j++){
        for(int k=1;k<=j;k++)a[j]=a[j]-b[k]*a[j-k];
        a[j]=a[j]/b[0];
    }
    return a;
}
struct Functions{
    C6 f,q,t;
    Functions(Z r,int beta){
        Z x=r-1;
        C6 p{x*x*x*(x-3),x*x*(4*x-9),x*(6*x-9),4*x-3,1,0};
        C6 d{p[0]+r*r*(8*r+beta),p[1]+r*(24*r+2*beta),p[2]+24*r+beta,p[3]+8,1,0};
        f=divide(p,d);
        q=divide(f,{r*r,2*r,1,0,0,0});
        C6 y=divide(f,{r,1,0,0,0,0});
        for(int j=0;j<5;j++)for(int k=0;k<=j;k++)t[j]=t[j]+(k+1)*f[k+1]*y[j-k];
    }
};
void circle(int beta,string tag){
    const int n=2048;
    R h=pi()/n,depth=0;
    Sizes total;
    array<R,4> cost{};
    for(int i=n-1;i>=0;i--){
        R a,b,th=h*span(i,i+1);
        arb_sin_cos(a.x,b.x,th.x,prec);
        Z z(b,neg(a)),r=4+z;
        Functions g(r,beta);
        auto &f=g.f;
        Z W=z/f[0],W1=(1-W*f[1])/f[0];
        R speed=100;
        Sizes cell;
        for(int j=0;j<4;j++){
            Z u(span(j,j+1)/8);
            C6 P;
            for(int k=0;k<5;k++)P[k]=0-g.q[k]-u*g.t[k];
            for(int k=0;k<8;k++){
                Z p=P[0]+Z(span(k,k+1)/12800);
                Z L=W*W*p,Lt=Z(0,-1)*z*W*(2*W1*p+W*P[1]);
                check(0<L.im()||(i<n/2?0<Lt.im():Lt.im()<0),"orientation");
                check(0<magnitude(p),"nonvanishing");
                R re=(magnitude(L)+L.re())/2;
                if(!(0<re))speed=0;
                else if(!(speed<root(re))) speed=down(root(re));
                cell.cover(measure(f[0],f[1],2*f[2],6*f[3],1/p,P[1]/p,2*P[2]/p,6*P[3]/p,24*P[4]/p,1,256));
            }
        }
        // Independently bound J numerator using an affine chord in h and
        // h(1/2-h) <= 1/16. No complex midpoint tightening.
        R best;
        auto num=[&](Z p,Z a1,Z a2)->Z{return f[0]*(5*a1*a1-8*p*a2)-4*f[1]*p*a1;};
        R curv=up(magnitude(num(g.t[0],g.t[1],g.t[2])))/16;
        for(Z a0:{Z(0),Z(R(1)/1600)})for(Z u:{Z(0),Z(R(1)/2)}){
            best=maxupper(best,magnitude(num(g.q[0]+u*g.t[0]-a0,g.q[1]+u*g.t[1],g.q[2]+u*g.t[2])));
        }
        R pmin=down(magnitude(g.q[0]+Z(span(0,1)/2)*g.t[0]-Z(span(0,1)/1600)));
        check(0<pmin,"pmin");
        R sharp=(best+curv)/(16*sq(pmin)*root(pmin));
        if(sharp<cell.e1)cell.e1=sharp;
        for(int j=0;j<4;j++)cost[j]=cost[j]+h*(j==3?cell.e3:cell.e1)*expR(neg((j==0?1:j==1?4:j==2?8:16)*depth));
        total.add(cell,h);depth=depth+h*speed;
    }
    check(total.e1<dec("1.05") && total.e3<76 && total.m<dec("1.5") && total.t<20 && dec("1.82")<depth,"complex arc");
    check(cost[0]<dec(".25") && cost[1]<dec(".027") && cost[2]<dec(".012") && cost[3]<dec(".0059"),"attenuation");
    total.report(tag+".arc");output(tag+".depth",depth);
    for(int i=0;i<4;i++)output(tag+".weight"+to_string(i),cost[i]);
}
void envelope(int beta,string tag){
    Sizes low=interior(beta,false),high=interior(beta,true);
    low.report(tag+".low");high.report(tag+".high");
    check(low.e1<dec(".96") && low.e3<dec(".84") && low.m<dec(".12"),"real low");
    check(high.e1<dec(".94") && high.e3<(beta==4?dec("4.4"):dec("2.3")) && high.m<dec(".24"),"real high");
    circle(beta,tag);
}
void exteriorChecks(int beta,string tag){
    const int count=1536;
    R length;
    for(int i=0;i<count;i++){
        R p=span(i,i+1)/count;
        Poly x(p/4,1),y=Poly(1)-x;
        Poly a=y*y*y*(Poly(1)-4*x);
        Poly f=a/(a+x*(Poly(8)+beta*x));
        for(R h:{R(0),R(1)/2}){
            Poly v=f*(Poly(1)-h*(x*f.derivative()));
            R slope=2*v[0]+x[0]*v[1];
            if(x[0]<R(1)/10)check(0<slope,"outer monotonicity");
            else if(R(1)/5<x[0])check(slope<0,"inner monotonicity");
            else check(R(1)/1600<sq(x[0])*v[0],"turning");
        }
        Poly X(5+5*p,1);
        Poly g=numer(X)/denom(X,beta);
        check(0<g[1] && sq(dec(".036"))+R(1)/1600<g[0]/sq(X[0]),"barrier");
        length=length+5/(count*g[0]);
    }
    output(tag+".length",length);check(30<length,"length");
    Poly r(5,1),f=numer(r)/denom(r,beta);
    Poly p=f*(Poly(1)+(span(0,1)/2)*(r*f.derivative()))/(r*r)-Poly(span(0,1)/1600);
    R k0=dec(".037"),k1=dec(".051"),n=root(2),X=dec("1.08")*n;
    check(sq(k0)<p[0] && p[0]<sq(k1) && magnitude(f[0]*p[1]/(4*p[0]))<dec(".025"),"arc start");
    R k=R(27)/(32*(32+beta));
    check(132<pi()/k && 2*coshR(X/2)/(dec(".036")*sinhR(X/2))<90,"exterior value");
    check(1+8/(40*260*sq(dec(".036"))*n*sq(sinhR(X)))<sq(dec("1.05")),"current");
    R g=dec(".003"),slope=dec(".025")+k1*20/(4*256*(1-g));
    R amp=(90*root(k1*(1+g))+(2+slope*90/n)/root(k0*(1-g)))/(2*root(2*pi()/k));
    output(tag+".start",amp);check(amp<dec("1.25"),"initial amplitude");
    check(2*expR(neg(dec("3.3")*n))*pw(n,3)<dec(".1") && n*sinhR(dec(".52")/n)<dec(".55"),"thermal");
    R H=beta==4?dec("2.36"):dec("1.29"),E3=beta==4?dec("4.4"):dec("2.3");
    check(27*sinhR((E3/(2*(1-dec(".24")/18))+dec(".1"))/27)<H,"UV");
    check(expR(dec("1.05")/32)<dec("1.04") && R(3)/1024<g,"phase");
    R m=16,B=dec("1.04"),d=expR(neg(dec("1.82")*m)),z=dec("1.25")/root(m);
    R j=dec("1.05"),t=pw(m,3);
    check(B*(j+(1+B*d)*z)/(1-B*(77+B*dec(".006"))/(2*t))<2,"arc maximum");
    check(B*(t*z*d+dec(".006"))<dec(".007"),"bad amplitude");
    check(dec(".007")*expR(dec(".425")/t)+j*t*sinhR(dec(".425")/t)<dec(".47"),"uniform tail");
}
R improved(int i,R H,R D){
    R n=root(i*(i+1)),m=i<3?R(3):n,J=dec("1.05");
    R L=dec(".47")/pw(n,3);
    if(i<16){
        R ed=(i<4?dec(".25"):i<8?dec(".027"):dec(".012"))/n;
        R d=expR(neg(dec("1.82")*n)),u=dec("1.25")/root(n),k=dec(".48")/n;
        R den=1-(dec("1.05")/n+ed)/2;
        check(R(1)/2<den,"independent contraction");
        R G=d*u+ed*(J+(1+d)*u)/(2*den);
        L=G*expR(k)+J*sinhR(k);
    }
    return (2*i+1)*D*(sq(n*L)/2+sq(dec(".55"))*logR(m/n)+sq(H/(2*sq(m))));
}
