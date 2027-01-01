// Outward complex disks for the extremal contour. Compile without fast-math, FMA off.
// All path choices are proposals. Differences of dyadic endpoints are enclosed.
#include <complex>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cfenv>
using Z=std::complex<double>;
using std::abs;
const double pad=1.000000000001, err=1.e-14;
double normZ(Z z){
 double v=std::sqrt(z.real()*z.real()+z.imag()*z.imag());
 if (!(v<=1e80 && (v>=1e-110 || z==Z(0)))) throw 8;
 return v;
}
struct Ball {
 Z z; double r;
 Ball(double t=0):z(t),r(0){}
 Ball(Z v,double h=0):z(v),r(h){if(!(0<=h && h<1e80)) throw 9;}
 double u()const{return (normZ(z)+r)*pad+1e-135;}
 double l()const{return normZ(z)/pad-r-1.e-135;}
};
Ball operator+(Ball a,Ball b){return {a.z+b.z,pad*(a.r+b.r+err*(normZ(a.z)+normZ(b.z)))+1e-135};}
Ball operator-(Ball a){return {-a.z,a.r};}
Ball operator-(Ball a,Ball b){return a+(-b);}
Ball operator*(Ball a,Ball b){return {a.z*b.z,pad*((normZ(a.z)+a.r)*b.r+(normZ(b.z)+b.r)*a.r+err*normZ(a.z)*normZ(b.z))+1e-135};}
Ball operator*(double t,Ball b){return {t*b.z,pad*std::abs(t)*(b.r+err*normZ(b.z))+1e-135};}
Ball operator/(Ball a,Ball b){
 if(!(b.l()>1.e-40 && b.u()<1.e40))throw 1;
 Z z=(a.z*std::conj(b.z))/std::norm(b.z);
 return {z,pad*(a.r+(b.r+err*normZ(b.z))*normZ(z))/b.l()+1e-135};
}
struct Mat {Ball a,b,c,d;};
Mat operator*(Mat A,Mat B){return {A.a*B.a+A.b*B.c,A.a*B.b+A.b*B.d,A.c*B.a+A.d*B.c,A.c*B.b+A.d*B.d};}
struct ODE{
 Ball b,c,d,U,V; // z^2 f''+(b+cz+dz²)f'+(U+Vz)f=0
 Mat step(Ball x,Ball h){
    Ball r=h/x,k=r*r,P=(b/x+c+d*x)*r,Q=k*(c+2*d*x),H=k*(U+V*x),J=h*k*d,K=h*k*V;
    Ball u,v(1),t,A,B,T=h,y(1),g,Y=h,G=h;
    for(int n=0;n<250;n++){
        Ball a=-(P+(2*n)*r)/(n+2),f=-(H+n*Q+(n*(n-1))*k)/((n+1)*(n+2)),e=-(K+(n-1)*J)/((n+1)*(n+2));
        Ball w=a*t+f*v+e*u, W=a*T+f*B+e*A;
        u=v;v=t;t=w;A=B;B=T;T=W;
        y=y+t;g=g+(n+2)*t;Y=Y+T;G=G+(n+2)*T;
        if(n>=8 && n%4==0){
            double M=std::max({u.u(),v.u(),t.u(),A.u(),B.u(),T.u()});
            if(M<1.e-14 && 2*r.u()+P.u()/n+1.25*(k.u()+Q.u()/n+H.u()/(n*n))+1.57*(J.u()/n+K.u()/(n*n))<.799){
                Ball ee(Z(0),6*M),eg(Z(0),(5*n+40)*M);
                return {y+ee,Y+ee,(g+eg)/h,(G+eg)/h};
            }
        }
    }
    throw 2;
 }
 Mat shoot(Z target,int N,double L){
    Z z=-std::polar(normZ(b.z)/L,arg(-b.z)*.76); Ball x(z),q=x/b;
    Ball u(1),v,f(1),g,t;
    for(int n=0;n<=N;n++){
        t=-q*((n*(n-1)+n*c+U)*u+x*(V+(n-1)*d)*v)/(n+1);
        if(n==N)break;
        f=f+t;g=g+(n+1)*t;v=u;u=t;
    }
    Ball mu=b/x;
    double gap=mu.z.real()-mu.r-(2-c).u()-(d*x).u()-(U.u()+(V*x).u())/(N+1)-1e-6;
    if(!(gap>.1 && mu.u()<1.e5))throw 3;
    double e=1.000001*((N+1)*mu.u()*t.u()+(x*(V+N*d)*u).u())/gap;
    f=f+Ball(0.,e/(N+1));g=(g+Ball(0.,e))/x;
    // Spiral, sampled by straight chords. Check half-turn and orientation at both ends.
    double ph=arg(z/-1.), th=arg(target/-1.);
    if(!(std::abs(ph)<1.58 && std::abs(th)<1.58 && normZ(target)>normZ(z)))throw 4;
    double len=log(normZ(target)/normZ(z));
    std::vector<Mat> ms;
    double tau=0; Z p=z;
    while(tau<1){
        double stiff=normZ(b.z/p+c.z+d.z*p);
        double h=std::min(.15,1.05/(stiff+.01))/std::hypot(len,th-ph);
        tau=std::min(1.,tau+h);
        Z y=tau>=1?target:-std::polar(normZ(z)*exp(len*tau),ph+(th-ph)*tau);
        if(!(y.real()<0 && p.real()<0))throw 5;
        ms.push_back(step(p,Ball(y)-Ball(p)));p=y;
        if(ms.size()>300)throw 6;
    }
    while(ms.size()>1){
        int j=0;
        for(int i=0;i<int(ms.size());i+=2)
            ms[j++]=i+1<int(ms.size())?ms[i+1]*ms[i]:ms[i];
        ms.resize(j);
    }
    return ms[0]*Mat{f,0,g,0};
 }
};
extern "C" int tube(int s,int m,double wr,double wi,double rw,double er,double ei,double re,int N,double L,double *out){
 try{
    if(fegetround()!=FE_TONEAREST || !(wi>rw))return 100;
    Ball w(Z(wr,wi),rw),E(Z(er,ei),re),i(Z(0,1)),a=2*i*w,k=2*a-2*m*i;
    Ball G=2*m*w-w*w-E;
    int p=1-2*s;
    Ball A=2*(1-s)-2*a;
    ODE left{a,2-A+2*p,k,G-p*a+s*(s-1)+p*(p+1-A),p*k};
    ODE right{k,2*(s+1)+2*a,a,G+(2*s+1)*a+s*(s+1),(2*s+1)*a};
    // fixed dyadic matching point x=-1. Both evaluation coordinates coincide there.
    Mat u=left.shoot(-1.,N,L), v=right.shoot(-1.,N,L);
    // y_left=z^p f, z=1/x, x=-1 => y=-f, y'=f'-p*f.
    Ball F=-u.a*v.c-v.a*(u.c-p*u.a)-(k-a-2*s)*u.a*v.a;
    out[0]=F.z.real();out[1]=F.z.imag();out[2]=F.r;
    return std::isfinite(F.u())?0:7;
 }catch(int e){return e;}
}
