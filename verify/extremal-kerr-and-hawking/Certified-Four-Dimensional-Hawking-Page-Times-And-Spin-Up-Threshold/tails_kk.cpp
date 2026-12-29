#define main radiation_main
#include "kerr_page_r2_cert.cpp"
#undef main
// Excited, even l=2,m=0. Only small c is used.
static A quadrupole(A c){
    A z=c*c;
    require(abs(c)<A("0.3"),"even scalar branch");
    constexpr int n=24;
    std::array<A,n+1>d,e,y;
    auto b2=[](int j)->A{return j?A(j*j)/(4*j*j-1):A(0);};
    for(int k=0;k<=n;k++){
        int j=2*k;
        d[k]=j*(j+1)-z*(b2(j)+b2(j+1));
        e[k]=-z*sqrt(b2(j+1)*b2(j+2));
    }
    y[1]=1;A mu=mid(d[1]);
    for(int it=0;it<10;++it){
        y[0]=mid(e[0]/(mu-d[0]));A t=0;
        for(int i=n-1;i>=2;--i){
            t=mid(-e[i-1]/(d[i]-mu+e[i]*t));y[i]=t;
        }
        mu=mid(d[1]+e[0]*y[0]+e[1]*t);
    }
    for(int i=2;i<n;i++) y[i]=mid(y[i]*y[i-1]);
    A err=0;
    for(int i=0;i<n;++i)err=err+abs((d[i]-mu)*y[i]+e[i]*y[i+1]+(i?e[i-1]*y[i-1]:A(0)));
    err=err+abs(e[n-1]*y[n-1]);
    A E=inflate(mu,upper(err));require(E>0 && E<20-z,"quadrupole");
    return E;
}
static void kk(int i,int h){
    Precision bits(576);
    int l=h<1?0:(h<4?1:2),m=h-l*l-l;
    int x=std::array<int,8>{0,2500,5000,7500,9000,9900,9990,9999}.at(i);
    A a=A(x)/10000,p=1+sqrt(1-a*a),k=(p-1)/(2*p);
    A w=k+std::max(0,m)*a/(2*p);
    Wave mode(0,2*l,w,false,a,(l==2 && !m)?1:m);
    if(l==2 && !m){
        mode.m=0;mode.k0=w*a*a;
        mode.L=quadrupole(a*w)+a*a*w*w;
    }
    auto J=mode.amplitude();
    A G=(2*p*w-m*a)*power(w,2*l+1)/power(abs(J.z),2);
    require(G>0 && G<1 && upper(G)-lower(G)<A("1e-18"),"transmission accuracy");
    // Exact potential at the bath, including the radial measure term.
    A U=100+a*a,delta=U-20,P=2000+60*a*a+power(a,4);
    A V=delta*(mode.L*U*U+P)/power(U,4);
    std::cout<<"kk "<<x<<" "<<l<<" "<<m<<" "<<interval(w,22)<<" "<<interval(mode.L,22)
             <<" "<<interval(V,22)<<" "<<interval(G,22)<<"\n";
}
static void infinite(){
    Precision bits(224);
    A l=32,w=2*l/25,T=1/(8*pi()),e=expa(-2*l);
    A width=A(15)/4+2*loga(16);
    require((1-1/(4*l*l))/54-power(A(2)/25,2)>power(A(109)/1000,2),"slab");
    require(width*109/1000>1 && 8*T/power(A(36)/1000,2)<250 && w/T>2*l,"infinite constants");
    require(expa(-2)*power(A(33)/32,9)<A(1)/5,"series ratio");
    A k=250*e/(l*l),R=10+4*(l+1)/w;
    A f=l*(k*w*w*w/3+2*T*e*(w+T));
    A H=l*(k*w*w/2*(A(5)/2-loga(k*w))+2*T*e*(3+w/T));
    A g=l*l*(l+1)/3*200000*power(l+1,4)*(k*(w*w/2+loga(2*R*w)+4)+2*T*e*(1+1/(w*w)));
    std::cout<<"angular "<<interval(5*f/4,38)<<" "<<interval(5*H/4,38)<<" "<<interval(5*g/4,38)<<"\n";
    A cutoff=A(5)/2,Z=2*T*expa(-cutoff/T);
    f=0;H=0;g=0;
    for(int i=1;i<=12;++i){
        A d=A(4*i)/(2*pi());
        f=f+d*Z*(cutoff+T);H=H+d*Z*(3+cutoff/T);
        g=g+d*i*(i+1)/3*200000*power(i+1,4)*Z*(1+1/(cutoff*cutoff));
    }
    std::cout<<"uv "<<interval(f,38)<<" "<<interval(H,38)<<" "<<interval(g,38)<<"\n";
}
// Interval signs of the derivative of (scalar potential + w^2 - local frequency^2).
struct Poly{
    std::array<A,12> c{};
    Poly()=default;
    Poly(A x){c[0]=x;}
    Poly der()const{Poly p;for(int i=1;i<12;++i)p.c[i-1]=c[i]*i;return p;}
};
static Poly operator+(Poly x,const Poly&y){for(int i=0;i<12;i++)x.c[i]=x.c[i]+y.c[i];return x;}
static Poly operator-(Poly x,const Poly&y){for(int i=0;i<12;i++)x.c[i]=x.c[i]-y.c[i];return x;}
static Poly operator*(const Poly&x,const Poly&y){
    Poly p;
    for(int i=0;i<12;i++)for(int j=0;j<12;j++){
        if(i+j<12)p.c[i+j]=p.c[i+j]+x.c[i]*y.c[j];
        else require(arb_is_zero((x.c[i]*y.c[j]).v),"degree");
    }
    return p;
}
static void small(){
    A a=hull(0,A(1)/100),z=a*a,p=1+sqrt(1-z);
    A L=hull(A("0.998"),A("1.034")),h=hull(-A("0.0008"),A("0.0008")),v=hull(0,A("0.0001"));
    Poly r(p);r.c[1]=1;
    Poly U=r*r+Poly(z),D=U-Poly(A(2))*r;
    Poly P=Poly(A(2))*r*r*r+Poly(z)*r*r-Poly(4*z)*r+Poly(z*z);
    Poly F=D*(Poly(A(1))*U*U+Poly(hull(0,A(1)/1024)/L)*P)+Poly(2*h/L)*U*U*U-Poly(v/L)*U*U;
    Poly B=F.der()*U-Poly(A(4))*F*U.der();
    for(int i=0;i<8;i++)require(i<3?B.c[i]>0:B.c[i]<0,"Kerr single barrier");
    for(int i=8;i<12;i++)require(arb_is_zero(B.c[i].v),"polynomial");
    A t=A("0.080"),o=A("0.00251"),T=1/(8*pi()),l=32;
    A W=(A(15)/4+2*loga(16))*A("0.999");
    require(1/(200*p)<o && A("0.998")*A("0.999")/54-power(t+o,2)>power(A("0.107"),2),"scalar slab");
    require(W*A("0.107")>A("0.99") && (t-o)/T>A("1.94"),"scalar exponent");
    A e=expa(-A("1.94")*l),n=100*e;
    require(8*t*(t+o)*e/power(A("0.035"),2)<A("0.01") &&
            9*t*(t+o+T/l)/power(A("0.035"),2)<100,"signed flux");
    require(power(A(33)/32,5)*expa(-A("1.94"))<A(1)/5,"scalar series ratio");
    A w=t*l;
    A f=l*(n*w*w/2+2*T*e*(w+T)),H=l*(w*n*(2-loga(n))+2*T*e*(3+w/T)),J=l*l*(w*n+2*T*e);
    std::cout<<"scalarKerr "<<interval(5*f/4,38)<<" "<<interval(5*H/4,38)<<" "<<interval(5*J/4,38)<<"\n";
}
int main(int argc,char**argv){
    try{
        require(argc==2,"pass job");
        int n=std::stoi(argv[1]);
        if(n==72)infinite();else if(n==73)small();
        else {require(n>=0 && n<72,"label");kk(n/9,n%9);}
        flint_cleanup();return 0;
    } catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
