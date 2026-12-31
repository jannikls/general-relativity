// FLINT/Arb. Rigorous monotone quadrature and proof arithmetic, followed by
// a separate P1 Galerkin experiment on the limiting variation (not an error bound).
#include <flint/arb.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
constexpr int P=256;
struct R {
    arb_t v;
    R(long i=0){arb_init(v); arb_set_si(v,i);}
    ~R(){arb_clear(v);}
    R(const R& z){arb_init(v); arb_set(v,z.v);}
    R& operator=(const R& z){arb_set(v,z.v);return *this;}
    void print() const {arb_printn(v,27,0);}
};
#define BIN(OP,FN) R operator OP(const R& a,const R& b){R r; FN(r.v,a.v,b.v,P); return r;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
R ex(const R&a){R r;arb_exp(r.v,a.v,P);return r;}
R sq(const R&a){return a*a;}
R root(const R&a){R r;arb_sqrt(r.v,a.v,P);return r;}
R span(const R&a,const R&b){R r;arb_union(r.v,a.v,b.v,P);return r;}
void lt(R a,R b){if(!arb_lt(a.v,b.v)){std::fprintf(stderr,"interval separation failed\n");std::abort();}}
R mu(int m){R u=R(1)/2;for(int k=1;k<=m;k++)u=u*(2*k)/(2*k+1);return u;}
struct Profile {
    R f,df,d2;
    Profile(R t) {
        R x=t-1,z=1/(1-x*x);
        f=ex(1-z); df=-2*x*z*z*f;
        d2=f*(4*x*x*sq(sq(z))-2*z*z-8*x*x*z*z*z);
    }
};
R flux(int m,int n){
    R sum;
    for(int i=1;i<n;i++)sum=sum+sq(Profile(R(i)/n).f);
    return m*mu(m)*span(sum,sum+1)/n;
}
void proof(int m){
    R j=flux(m,32768),eps=R(1)/1000000000000000L;
    lt(R(2)/15,j);lt(j,R(7)/10);
    // Regression windows for the specified profile, separate from the proof bounds.
    R low=R(m==2?2621:3370)/10000;
    lt(low,j);lt(j,low+R(3)/10000);
    R q=ex(1);
    lt(8/q,3);lt(4*256/(q*q*q)+8*27/(q*q)+8/q,100);
    lt(q*q,8);
    R X=3000*eps;
    R linear=8*(5*R(3)/4+7*R(3)/2+7*3);
    R lip=472*eps+300000*eps*eps;
    lt(8*lip,R(1)/2);
    lt(8*(linear*eps+7500*eps*eps+lip*X),X);
    lt(8*(13*R(3)/4+37*R(3)/2+13*3),1000);
    R monopole=8500*eps*eps+lip*X;
    lt(monopole,1500000*eps*eps);
    lt(2*(2+eps/3)*monopole,8000000*eps*eps);
    lt(4*X,R(1)/2);lt(2*X+eps/4,R(1)/4);lt(2*eps,R(1)/8);
    R h=2*eps,g=1/(1-h),g2=sq(g),g3=g*g2;
    lt(g2-1,5*eps);lt(12*eps*g3,13*eps);
    lt(g2-1-2*h,13*eps*eps);lt(6*eps*(g3-1),37*eps*eps);
    lt(6*eps*(g-1),13*eps*eps);
    lt(5*eps*g,6*eps);lt(6*eps*g3,7*eps);lt(6*eps*g,7*eps);
    R dw=6*eps*(1+h)/root(12),dwt=(200+436*eps)*eps/root(12);
    lt(dw,2*eps);lt(dwt,60*eps);
    R den=R(65)/100;
    lt(den,R(2)/3/sq(1+h));
    R c=26*eps*eps/den,ct=(655*eps*eps+26*eps*c)/den;
    lt(c,50*eps*eps);lt(ct,1100*eps*eps);
    lt(g2*(dw+c),3*eps);lt(g2*(dwt+ct)+13*eps*(dw+c),70*eps);
    lt(70*eps+(1+h)*5*eps/2+15*eps*eps,80*eps);
    lt(6+36+2*80*80*g2,30000);
    R v=1/(1-4*X);lt(sq(sq(sq(v))),R(8)/7);
    R M=1+span(-1,1)*8000000*eps;
    R r=1+span(-1,1)*2*X;
    R A=sq(sq(r));
    lt(j,M*M);lt(j,2*A);
    R Q=4*A*(M*M-A)/(j*j);
    lt(Q,R(1)/100000);
    std::printf("m=%d certificate |J|/eps^2=",m);j.print();
    std::printf(" M/eps=");M.print();std::printf(" A/(16pi eps^2)=");A.print();
    std::printf(" Q=");Q.print();std::printf(" PASS\n");
}
void variation(int m,int n) {
    R l=m*(m+1),k=R(m)+R(1)/2,h=R(2)/n;
    R diag=1/h+k*k*h/3,off=k*k*h/6-1/h;
    std::vector<R> d(n+1,2*diag),u(n+1);
    d[0]=d[n]=diag+k;
    R integral,energy;
    for(int i=0;i<n;i++)for(int s:{-1,1}){
        R a=(1+s/root(3))/2,t=(i+a)*h;
        Profile p(t);
        R load= -1*ex(t/2)*((l+2)*p.f/4+p.df/2)*h/2;
        u[i]=u[i]+load*(1-a);u[i+1]=u[i+1]+load*a;
        integral=integral+sq(p.f)*h/2;
    }
    for(int i=1;i<=n;i++){
        R ratio=off/d[i-1];d[i]=d[i]-ratio*off;u[i]=u[i]-ratio*u[i-1];
    }
    u[n]=u[n]/d[n];for(int i=n-1;i>=0;i--)u[i]=(u[i]-off*u[i+1])/d[i];
    for(int i=0;i<n;i++)for(int s:{-1,1}){
        R a=(1+s/root(3))/2,t=(i+a)*h;
        Profile p(t);
        R f=p.f,fp=p.df,fpp=p.d2,w=ex(t/2);
        R y=u[i]*(1-a)+u[i+1]*a,dy=(u[i+1]-u[i])/h;
        R K=3*f*f/2+2*fp*fp/l+2*l/(l-2)*sq(f/2-fpp/l);
        // Weak form after multiplication by alpha. Test by exp(t/2).
        R H=w/2*(f*dy-f*f*w/2)-(1+l)*f*y*w/4+K*ex(-3*t)/8;
        energy=energy+h*H;
    }
    R j=m*mu(m)*integral/2,dm=energy*mu(m);
    std::printf("P1 m=%d n=%d j=",m,n);j.print();std::printf(" dm=");dm.print();
    std::printf(" slope(k=1/2)=");(8*dm/sq(j)).print();std::printf("\n");
    lt(R(1)/4,dm);lt(dm,1);
    if(n==8192){
        R low=R(m==2?45247:71343)/100000;
        lt(low,dm);lt(dm,low+R(2)/100000);
    }
}
int main(){
    std::printf("precision=%d bits\n",P);
    for(int m:{2,3}){
        proof(m);
        for(int n:{128,512,2048,8192})variation(m,n);
    }
    flint_cleanup();
}
