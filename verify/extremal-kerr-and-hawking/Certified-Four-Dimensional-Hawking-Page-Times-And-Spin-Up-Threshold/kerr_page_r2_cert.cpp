// M=1. Ball certificates and serialized positive quadrature. See the accompanying manuscript.
#include <grproof/arb_core.hpp>
#include <flint/arb_hypgeom.h>
#include <iostream>
#include <sstream>
#include <array>
#include <cmath>
using namespace grproof;
using A=Arb;
using C=Acb;
using Pair=std::array<C,2>;
static A expa(A x) { arb_exp(x.v,x.v,precision); return x; }
static A loga(A x) { require(x>0,"log domain"); arb_log(x.v,x.v,precision); return x; }
static A sinhA(A x) {arb_sinh(x.v,x.v,precision);return x;}
static A coshA(A x) {arb_cosh(x.v,x.v,precision);return x;}
static std::string interval(A x,int places=30) {return x.canonical(places);}
static A maxA(A x,A y){A z;arb_max(z.v,x.v,y.v,precision);return z;}
static A minA(A x,A y){return -maxA(-x,-y);}
static A powi(A x,int n){return n<0?1/power(x,-n):power(x,n);}
static A edge(int n){return A(5)/2*powi(2,-n);}
static A barrier(int j,A l,A w) {
    // M21 of the lower comparison array. V is single humped.
    auto pot=[&](A r) {
        A f=(1-2/r)/(r*r);
        if(j==1) return f*(l+A(1)/2)*(l+A(1)/2+(3-r)/sqrt(r*(r-2)));
        return f*(l*(l+1)+(2-j*j*A(1)/2)/r);
    };
    A u=1,v=0,r0=A(2)+A(1)/2048, q0=pot(r0)-w*w;
    for(int i=1;i<=640;++i){
        A r=2+(r0-2)*17/16,q=pot(r)-w*w;
        if(q<0 && r>5)break;
        A h=r-r0+2*loga(A(17)/16),b=minA(q0,q);
        if(b>0){
            A k=sqrt(b),ch=coshA(k*h),sh=sinhA(k*h);
            A t=ch*u+sh*v/k;
            v=k*sh*u+ch*v;u=t;
        }
        q0=q;r0=r;
    }
    return v;
}
static std::string tail(int j,int b) {
    Precision bits(160);
    A l=A(b)/2,d=(2*l+1)*(j?2:1)/(2*pi()),T=1/(8*pi());
    std::ostringstream o;
    static constexpr int ends[5][24]={
        {40,0,40,0,24,0,14,0,10,0,6,0,5,0,4,0,4,0,3,0,3,0,2,0},
        {0,58,0,28,0,16,0,11,0,9,0,6,0,5,0,4,0,3,0,3,0,2,0,2},
        {0,0,40,0,24,0,14,0,10,0,6,0,5,0,4,0,4,0,3,0,3,0,2,0},
        {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
        {0,0,0,0,24,0,14,0,10,0,6,0,5,0,4,0,4,0,3,0,3,0,2,0}};
    A factor=d*l*(l+1)/3*200000*power(l+1,4);
    auto tor=[&](A w,A v)->A{
        if(b==0)return 0;
        if(j==1)return factor*8*w*(1+w*w/3)/(v*v);
        A R=10+4*(l+1)/w;
        return factor*8*T/(v*v)*(w*w/2+loga(2*R*w)+4);
    };
    if(b<24){
        int n=ends[j][b];
        require(n>0,"cutoff");
        A w=edge(n),v=barrier(j,l,w);
        require(v>0,"IR barrier");
        A k=8*T/(v*v);
        require(k*w<1,"IR size");
        A f=d*k*w*w*w/3,H=d*k*w*w*(A(5)/2-loga(k*w))/2,g=tor(w,v);
        o<<"ir "<<j<<" "<<b<<" "<<n<<" "<<interval(f,38)<<" "<<interval(H,38)<<" "<<interval(g,38)<<"\n";
        return o.str();
    }
    A f=0,H=0,g=0;
    for(int i=0;i<100;++i){
        A lo=l*i/500,hi=l*(i+1)/500,v=barrier(j,l,hi);
        A nz=0;
        if(v>0) nz=8*T*hi/(v*v);
        if(i>0){
            A thermal=1/(expa(lo/T)-1);
            nz=(v>0)?minA(nz,8*hi*hi*thermal/(v*v)):thermal;
            nz=minA(nz,thermal);
        } else require(v>0,"first bin");
        require(nz>0 && nz<1,"bin");
        g=g+(i?factor*(1+1/(lo*lo))*(hi-lo)*nz:tor(hi,v));
        f=f+d*(hi-lo)*hi*nz;
        H=H+d*(hi-lo)*nz*(2-loga(nz));
    }
    A w=l/5,z=d*2*T*expa(-w/T);
    f=f+z*(w+T);H=H+z*(3+w/T);
    g=g+factor*2*T*expa(-w/T)*(1+1/(w*w));
    o<<"shell "<<j<<" "<<b<<" "<<interval(f,38)<<" "<<interval(H,38)<<" "<<interval(g,38)<<"\n";
    return o.str();
}
// Scalar ground state of a fixed equatorial parity (l=|m| or |m|+1).
static A angular(int l,int m,A c) {
    require(l>=std::abs(m) && l-std::abs(m)<=1,"parity ground state");
    if(arb_is_zero(c.v))return l*(l+1);
    constexpr int n=36;
    std::array<A,n+1>d,e,y;
    auto b2=[&](int i)->A{if(i<=std::abs(m))return 0;return A(i*i-m*m)/(4*i*i-1);};
    for(int k=0;k<=n;k++){
        int i=l+2*k;
        d[k]=i*(i+1)-c*c*(b2(i)+b2(i+1));
        e[k]=-c*c*sqrt(b2(i+1)*b2(i+2));
    }
    A mu=mid(d[0]);y[0]=1;
    for(int it=0;it<10;++it){
        A t=0;
        for(int i=n-1;i>0;--i) {
            t=mid(-e[i-1]/(d[i]-mu+e[i]*t));y[i]=t;
        }
        mu=mid(d[0]+e[0]*t);
    }
    for(int i=1;i<n;i++) y[i]=mid(y[i]*y[i-1]);
    A err=0;
    for(int i=0;i<n;++i)err=err+abs((d[i]-mu)*y[i]+e[i]*y[i+1]+(i?e[i-1]*y[i-1]:A(0)));
    err=err+abs(e[n-1]*y[n-1]);
    A E=inflate(mu,upper(err));
    require(E<(l+2)*(l+3)-c*c,"angular gap");
    return E;
}
struct Dual {C z,t;};
struct Column {Dual f,g;};
struct Wave {
    int j,b,m;
    A a,s,l,w,p,d,k0,L,L1;
    bool tangent;
    Wave(int J,int B,A W,bool dy=false,A spin=0,int az=0):
        j(J),b(B),m(az),a(spin),s(-A(j)/2),l(A(b)/2),w(W),
        p(1+sqrt(1-a*a)),d(2*(p-1)),k0(w*a*a-a*m),
        L(l*(l+1)-s*(s+1)),L1(0),tangent(dy){
        if(!arb_is_zero(a.v)) {
            require(j==0 && !dy,"Kerr species");
            L=angular(b/2,m,a*w)+a*a*w*w-2*a*m*w;
        }
        if(dy && b) L1=-2*w*(1+s*s/(l*(l+1)));
    }
    Column step(A x,A h,int col)const {
        bool hor=col<0;
        A r=p+x,D=x*(x+d),D1=2*x+d;
        C P((1-s)*D1,-2*(w*r*r+k0)),P1(2*(1-s),-4*w*r),P2(0,-2*w);
        C Q(-L-2*s,(4*s-2)*w*r),Q1(0,(4*s-2)*w);
        Dual c0{},c1{C(col==1?0:1),0},c2{C(col==1?1:0),0};
        Dual f{c1.z+c2.z,0},g=c2;
        A hh=h*h,h3=hh*h;
        C B0=Q*hh,B1=P1*hh,E0=(Q1-P2)*h3,E1=P2*h3,H0=P*h;
        A H1=D1*h;
        A inv=hor?A(0):1/D;
        A eps=A("1e-48");
        for(int n=0;n<2000;++n){
            C B=B0+n*(B1+(n-1)*hh),E=E0+n*E1,H=(n+1)*(H0+H1*n);
            Dual next;
            C top=B*c1.z+E*c0.z;
            A scale=inv/((n+1)*(n+2));
            if(hor) next.z=-top/H;
            else next.z=-(top+H*c2.z)*scale;
            if(tangent) {
                C jac=B*c1.t+E*c0.t-L1*hh*c1.z+C(0,2*(n+1)*h)*(hor?next.z:c2.z);
                next.t=hor?-jac/H:-(jac+H*c2.t)*scale;
            }
            int u=n+(hor?1:2);
            f.z=f.z+next.z;g.z=g.z+u*next.z;
            if(tangent){f.t=f.t+next.t;g.t=g.t+u*next.t;}
            c0=c1;if(hor)c1=next;else{c1=c2;c2=next;}
            if(n>=48 && n%12==0){
                A last=upper(abs(c0.z)+abs(c1.z)+abs(c2.z)+abs(c0.t)+abs(c1.t)+abs(c2.t));
                if(!(last<eps))continue;
                A N=n, bn=(1+abs(P1)/N+(abs(Q)+abs(L1))/(N*N))*hh;
                A en=(abs(P2)/N+abs(Q1)/(N*N))*h3;
                A hn=(D1+(abs(P)+2)/N)*(1+1/N)*h;
                A den=hor?(d-(abs(P)+2)/N)*h:D;
                if(den>0 && (bn+en+(hor?A(0):hn))*4<3*den) {
                    auto grow=[&](Dual &t,A err) {t.z=inflate(t.z,err);if(tangent)t.t=inflate(t.t,err);};
                    grow(f,10*last);grow(g,(10*u+120)*last);
                    return {f,g};
                }
            }
        }
        throw std::domain_error("Taylor majorant at "+x.str());
    }
    Column ingoing(A R)const{
        A x=d/5;
        auto [y,yp]=step(0,x,-1);
        yp.z=yp.z/x;yp.t=yp.t/x;
        for(int i=0;i<600;++i){
            bool end=!(p+x+x/4<R);
            A h=end?R-p-x:x/4;
            require(h>0,"step");
            auto [u,up]=step(x,h,0);auto [v,vp]=step(x,h,1);
            auto merge=[&](Dual U,Dual V,A factor){
                Dual o{(U.z*y.z+V.z*(h*yp.z))*factor,0};
                if(tangent)o.t=(U.t*y.z+U.z*y.t+V.t*(h*yp.z)+V.z*(h*yp.t))*factor;
                return o;
            };
            Dual f=merge(u,v,1),g=merge(up,vp,1/h);y=f;yp=g;
            if(end)return {y,yp};
            x=x+h;
        }
        throw std::domain_error("radial path");
    }
    Column outgoing(A R)const{
        constexpr int N=80;
        A B=2*s+1;
        C G(2*(3*s+1),2*k0),F(-2*B*(s+1),-2*B*k0);
        Dual z{1,0},zp{},t{1,0},u{},v{};
        A res=0;
        for(int n=0;n<=N+2;++n){
            A c=n*(n+B)-L, e=a*a*(n-2+B)*(n-1+B)/(R*R);
            C h=(F-2*(n-1)*n-G*(n-1))/R;
            Dual row{c*t.z+h*u.z+e*v.z,0},next{};
            if(tangent)row.t=c*t.t-L1*t.z+h*u.t+C(0,2*(B+n-1))*u.z/R;
            if(n<N){
                C den(0,2*w*(n+1)*R);
                next.z=row.z/den;z.z=z.z+next.z;zp.z=zp.z-(n+1)*next.z/R;
                if(tangent){next.t=row.t/den;z.t=z.t+next.t;zp.t=zp.t-(n+1)*next.t/R;}
            } else res=res+abs(row.z)+abs(row.t);
            v=u;u=t;t=next;
        }
        // |Pz/Delta - 2 i K/Delta| <= A0/r for real w.
        A q=1-2/R;
        require(q>0,"infinity");
        A U=abs(L)+abs(F)/R+abs(B*(B+1))*a*a/(R*R)+abs(L1)+(tangent?2*abs(B)/R:A(0));
        A A0=2*abs(1+s)/q+2*abs(B);
        A margin=(N+1-A0)*q-U/N-(tangent?2/R:A(0));
        require(margin>0,"Volterra");
        A e=upper(res/margin);
        z.z=inflate(z.z,e/N);zp.z=inflate(zp.z,e/R);
        if(tangent){z.t=inflate(z.t,e/N);zp.t=inflate(zp.t,e/R);}
        return {z,zp};
    }
    Dual amplitude()const{
        A R=p+42/w,B=2*s+1;
        auto [z,zp]=outgoing(R);auto [y,yp]=ingoing(R);
        A D=(R-p)*(R-p+d);
        C H(s*(2*R-2)-B*D/R,2*(w*R*R+k0)),num=D*zp.z+H*z.z;
        C fac=C(0,-powi(w,(b+j)/2+1)*powi(R,j-1)/(2*w));
        Dual I{fac*(y.z*num-D*yp.z*z.z),0};
        if(tangent)I.t=fac*(y.t*num+y.z*(D*zp.t+H*z.t-C(0,2)*z.z)-D*(yp.t*z.z+yp.z*z.t));
        require(I.z.disjoint_from_zero() && I.t.finite(),"amplitude");
        return I;
    }
};
struct Panel {
    int j,b,n;
    bool dy;
    A lo,hi,a;
    int m;
    Panel(int J,int B,int N):j(J),b(B),n(N),dy(B>0),lo(edge(n)),hi(edge(n-1)),a(0),m(0) {
        if(j==0 && n>=41){
            dy=false;a=A(999)/1000;m=b/2;
            A sync=a*m/(2*(1+sqrt(1-a*a)));
            int i=n-41;
            if(i<3){
                lo=sync+(i?powi(2,i-1)/100:A(0));hi=sync+powi(2,i)/100;
            }else{
                hi=sync-(i==3?A(0):powi(2,i-4)/100);
                lo=sync-minA(powi(2,i-3)/100,sync*13/20);
            }
            require(lo<hi,"empty scalar panel");
        }
    }
    A highMajor()const{
        A p=1+sqrt(1-a*a),d=2*(p-1),q=2-p;
        A c=(hi+lo)/2,Y=(hi-lo)*5/6,W=c+Y,wmin=c-Y,mu=a*m/(2*p);
        require(wmin>0 && W*W<2*m+3,"angular disk");
        require(Y<d/(8*p) || 4*Y<3*abs(c-mu),"horizon disk");
        A K0=W+a*m,K=2*p*(abs(c-mu)+Y);
        A L=m*(m+1)+2*W*W+2*m*W;
        A t=d/10,X=42;
        A P1=2+4*p*W,Q=L+2*p*W;
        A last=0,z=1,F=1;
        for(int i=0;i<128;i++) {
            A k=i;
            A v=((k*k+P1*k+Q)*z+(2*W*k+2*W)*t*last)*2*t/(d*(k+1)*(k+1));
            F=F+(k+2)*v;last=z;z=v;
        }
        require((1+P1/128+Q/(128*128)+(2*W/128+2*W/(128*128))*t)*2*t/d<A(1)/2,"initial scalar majorant");
        F=F+300*(z+last);
        A B=sqrt(L)+1;
        A growth=expa((B+4*Y+4*q*Y/d)*loga(X/(t*wmin))+2*X/B+2*abs(2*q*c-a*m)*Y/(d*wmin));
        A G=2+2*K0,H=G;
        A Z=1,zt=1,zu=0,zv=0,res=0;
        for(int i=0;i<=82;++i){
            A k=i, row=(k*(k+1)+L)*zt+(H+2*k*k+G*(k+1))*W*zu/X+
                       k*k*W*W*zv/(X*X);
            A v=0;
            if(i<80) {
                v=row/(2*(k+1)*X);Z=Z+(k+2)*v;
            }else res=res+row;
            zv=zu;zu=zt;zt=v;
        }
        A a0=4+4*W+2*K*W/X;
        require(81-a0-(L+H*W/X+2*W*W/(X*X))/80>1,"complex Kerr Volterra");
        Z=Z+2*res;
        return F*growth*Z*power(W,m)*10000;
    }

    // Bound the scaled Jost function on a Bernstein ellipse, incl. |am|<=1/16.
    A major() const {
        if(m)return highMajor();
        A W=lo*41/16, Y=lo*17/16, wmin=lo*7/16;
        A h=A(j)/2,l=A(b)/2,B=l+1+h,t=A(1)/16;
        A L=abs(l*(l+1)-h*(h-1))+W/4;
        A V=abs(l*(l+1)-h*(h+1))+W/4;
        A U=4*h+2;
        A P1=2*(1+h)+8*W,Q=V+2*U*W;
        A last=0,z=1,F=1;
        for(int i=0;i<128;i++) {
            A k=i;
            A v=((k*k+P1*k+Q)*z+(2*W*k+U*W)*t*last)*t/((k+1)*(k+1));
            F=F+(k+2)*v;last=z;z=v;
        }
        require((1+P1/128+Q/(128*128)+(2*W/128+U*W/(128*128))*t)*t<A(1)/2,"initial majorant");
        F=F+300*(z+last);
        A X=42;
        A growth=expa((B+4*Y+A(1)/4)*loga(X/(t*wmin))+U*X/B);
        // Absolute scaled infinity recurrence on the same ray.
        A c=abs(1-2*h),G=2*abs(1-3*h)+A(1)/8,H=2*c*(abs(1-h)+t);
        A Z=1,zt=1,zu=0,res=0;
        for(int i=0;i<=81;++i){
            A k=i, row=(k*(k+c)+L)*zt+(H+2*k*k+G*(k+1))*W*zu/X;
            A v=0;
            if(i<80) {
                v=row/(2*(k+1)*X);Z=Z+(k+2)*v;
            }else res=res+row;
            zu=zt;zt=v;
        }
        A a0=2*abs(1-h)+2*c+4*Y+1;
        require(81-a0-(L+H*W/X)/80>1,"complex Volterra");
        Z=Z+2*res;
        // Bound J after cancellation of w powers in the Wronskian.
        return 16*F*growth*Z*powi(W,(b-j)/2+1)*power(60,j)*10000;
    }
};
static std::string integer(A x){
    Integer z;
    arf_get_fmpz(z.v,arb_midref(x.v),ARF_RND_NEAR);
    return z.str();
}
static std::string interpolate(const Panel& P){
    Precision bits(P.m || P.n>25?640:448);
    A M=P.major();
    int N=80;
    while(!(4*M/power(P.m?3:4,N)<A("1e-32")*(P.m?A(1):minA(A(1),P.lo)))){
        ++N;require(N<2400,"degree");
    }
    std::vector<A> cs(4*N);
    for(int k=0;k<4*N;k++){
        A t=A(k)/(2*N);arb_cos_pi(cs[k].v,t.v,precision);
    }
    std::vector<Dual> ys(N);
    for(int k=0;k<N;++k){
        A w=(P.hi+P.lo+cs[2*k+1]*(P.hi-P.lo))/2;
        Wave x(P.j,P.b,w,P.dy,P.a,P.m);
        ys[k]=x.amplitude();
    }
    std::ostringstream o;
    o<<"panel "<<P.j<<" "<<P.b<<" "<<P.n<<" "<<N<<" "<<P.dy<<"\n";
    for(int d=0;d<1+int(P.dy);++d){
        A e=A("1e-32"),scale=power(10,32);
        std::vector<std::string> terms;
        for(int i=0;i<N;++i){
            C c=0;
            for(int k=0;k<N;++k)c=c+(d?ys[k].t:ys[k].z)*cs[(i*(2*k+1))%(4*N)];
            c=c*C(i?2:1)/C(N);
            std::string r=integer(c.re()*scale),t=integer(c.im()*scale);
            e=e+abs(c-C(A(r)/scale,A(t)/scale));
            terms.push_back(r+" "+t);
        }
        while(terms.size()>1 && terms.back()=="0 0")terms.pop_back();
        int q=31;
        while(!(e<powi(10,-q))){--q;require(q> -50,"point accuracy");}
        o<<"poly "<<q<<" "<<terms.size()<<"\n";
        for(auto& row:terms)o<<row<<"\n";
    }
    return o.str();
}
struct Model {
    AcbPoly poly;
    A error;
    void read(A extra,std::istream& in){
        int q,n;
        std::string mark,r,t;
        in>>mark>>q>>n;
        require(mark=="poly" && q>=-50 && q<=31 && n>0 && n<=2400,"poly input");
        error=powi(10,-q)+extra;
        AcbPoly f,g,h;
        acb_poly_one(f.v);acb_poly_set_coeff_si(g.v,1,1);
        A scale=power(10,32);
        for(int i=0;i<n;++i){
            in>>r>>t;
            C c{A(r),A(t)};
            acb_poly_scalar_mul(h.v,f.v,c.v,precision);
            acb_poly_add(poly.v,poly.v,h.v,precision);
            acb_poly_shift_left(h.v,g.v,1);
            acb_poly_scalar_mul_2exp_si(h.v,h.v,1);
            acb_poly_sub(h.v,h.v,f.v,precision);
            acb_poly_swap(f.v,g.v);acb_poly_swap(g.v,h.v);
        }
        C fac(1/scale);acb_poly_scalar_mul(poly.v,poly.v,fac.v,precision);
    }
    C eval(A x)const{
        C y;acb_poly_evaluate(y.v,poly.v,C(x).v,precision);return y;
    }
    A variation(A x,A r)const{
        AcbPoly p;acb_poly_taylor_shift(p.v,poly.v,C(x).v,precision);
        A v=0;
        for(int i=acb_poly_length(p.v)-1;i>=1;--i){
            C c;acb_poly_get_coeff_acb(c.v,p.v,i);v=(v+abs(c))*r;
        }
        return v;
    }
};
using Triple=std::array<A,3>;
struct Integral {
    int j,b,n,leaves=0;
    bool dy;
    Model J,D;
    A center,half,mu,T,uph;
    int m=0;
    static constexpr int order=40;
    std::array<A,order> node,weight;
    explicit Integral(std::istream& in){
        std::string label;int N;
        in>>label>>j>>b>>n>>N>>dy;
        require(label=="panel" && j>=0 && b>=j && b<30 && n>0 && n<=60 && N>0 && N<2400,"header");
        Panel p(j,b,n);
        require(dy==p.dy,"derivative");
        center=(p.lo+p.hi)/2;half=(p.hi-p.lo)/2;
        uph=2*(1+sqrt(1-p.a*p.a));T=(uph-2)/(4*pi()*uph);mu=p.m*p.a/uph;m=p.m;
        // The majorant includes W, so remove that scale even for very small frequencies.
        A extra=4*p.major()/power(m?3:4,N)/(m?A(1):p.lo*41/16);
        J.read(extra,in);
        if(dy)D.read(extra,in);
        require(bool(in),"short panel");
        for(int i=0;i<order;i++){
            arb_hypgeom_legendre_p_ui_root(node[i].v,weight[i].v,order,i,precision);
        }
    }
    A top(A w)const{
        if(m)return uph*(w-mu)*power(w,b+1);
        A v=64*w*w;
        if(j==1)return (1+v)*power(w,b+1)/4;
        A h=power(w,b+2);
        if(j==0)return 4*h;
        if(j==2)return (4+v)*h;
        return (4+v/4)*(4+v)*h;
    }
    Triple value(A t)const{
        A w=center+half*t;
        C c=J.eval(t);
        int eta=(j==1)?-1:1;
        A den=expa((w-mu)/T)-eta;
        A f=top(w)/(den*power(abs(c),2));
        require(f>0 && 1+eta*f>0,"statistics");
        A g=m?f*m*1000/999:A(0);
        if(dy){
            A k=4*w;
            A d=j==1?-8*k/(1+4*k*k):-1/k;
            if(j>=2)d=d-8*k/(4+4*k*k);
            if(j==4)d=d-2*k/(4+k*k);
            g=f*(d-2*(D.eval(t)/c).re()+2*pi()*(1+eta/den));
        }
        return {w*f,eta*(1+eta*f)*loga(1+eta*f)-f*loga(f),g};
    }
    bool bound(A c,A r,Triple& errors) const{
        A w=center+half*c,rad=2*half*r,l=w-rad,h=w+rad;
        if(!(l>0 && rad<w/2))return false;
        A v=abs(J.eval(c)),u=J.variation(c,2*r);
        if(!(u+J.error<v/4))return false;
        A s=v-u,e=J.error/s;
        A den=expa((l-mu)/T)-1;
        if(j==1 && rad<T)den=maxA(den,A(1));
        if(m && h<mu)den=1-expa((h-mu)/T);
        bool sync=m && abs(w-mu)+rad<T;
        if(sync)den=1;
        if(!(den>0))return false;
        A numerator=m?uph*(abs(w-mu)+rad)*power(h,b+1):top(h);
        if(sync)numerator=uph*4*T*power(h,b+1);
        A nz=numerator/(den*s*s);
        if(!(nz<A(4)/5))return false;
        // log n is the sum of logs of right half-plane factors (or signed detuning).
        A minor=m?uph*(abs(w-mu)-rad)*power(l,b+1):power(l,b+(j==1?1:2))/4;
        if(sync)minor=uph*T*power(l,b+1)/2;
        if(!(minor>0))return false;
        A low=minor/((expa((h-mu)/T)+1)*power(v+u,2));
        A ln= -loga(low);
        require(ln>0 && ln<1800,"log branch");
        A gl=8/power(3,2*order);
        A diff=4*e;
        errors={nz*h*(diff+gl),nz*((ln+4)*diff+2100*gl),0};
        if(m)errors[2]=nz*(diff+gl)*m*1000/999;
        if(dy){
            A V=abs(D.eval(c))+D.variation(c,2*r);
            A M=1/l+200*h+7*(1+1/den)+2*V/s;
            errors[2]=nz*(M*(diff+gl)+8*(D.error/s+e*V/s));
        }
        return true;
    }
    Triple integrate(A c,A r,int depth){
        require(depth<=24 && leaves<10000,"quadrature depth");
        Triple err;
        if(!bound(c,r,err)){
            Triple a=integrate(c-r/2,r/2,depth+1),b1=integrate(c+r/2,r/2,depth+1);
            for(int i=0;i<3;i++)a[i]=a[i]+b1[i];
            return a;
        }
        ++leaves;Triple out{};
        for(int k=0;k<order;k++){
            Triple y=value(c+r*node[k]);
            for(int i=0;i<3;i++)out[i]=out[i]+weight[k]*y[i];
        }
        for(int i=0;i<3;i++)out[i]=r*inflate(out[i],2*upper(err[i]));
        return out;
    }
    std::string result(){
        auto [f,h,g]=integrate(0,1,0);
        A l=A(b)/2,d=half*(m?1:b+1)*(j?2:1)/(2*pi());
        g=m?g*d:g*d*l*(l+1)/3;f=f*d;h=h*d;
        require(f>0 && h>0,"positive panel");
        std::ostringstream o;
        o<<"integral "<<j<<" "<<b<<" "<<n<<" "<<leaves<<" "<<interval(f,37)<<" "<<interval(h,37)<<" "<<interval(g,37)<<"\n";
        return o.str();
    }
};
#ifdef REPLAY
#include "replay.hpp"
#else
int main(int argc,char**argv){
 try {
    require(argc>1,"command");
    std::string op=argv[1];
    if(op=="tail" && argc==4){
        int j=std::stoi(argv[2]),b=std::stoi(argv[3]);
        require((j==0||j==1||j==2||j==4) && b>=j && b<64 && (b-j)%2==0,"labels");
        std::cout<<tail(j,b);
    }else if(op=="flux" && argc==5){
        int j=std::stoi(argv[2]),b=std::stoi(argv[3]),n=std::stoi(argv[4]);
        require((j==0||j==1||j==2||j==4) && b>=j && b<24 && (b-j)%2==0 && n>0 && n<60,"labels");
        Precision bits(768);
        std::string x=interpolate(Panel(j,b,n));
        std::istringstream input(x);
        Integral integ(input);
        std::cout<<x<<integ.result();
    }else throw std::domain_error("usage");
    flint_cleanup();
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
#endif
