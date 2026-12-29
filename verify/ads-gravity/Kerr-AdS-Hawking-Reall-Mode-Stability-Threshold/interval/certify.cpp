// Spin-two Kerr--AdS pair, regular angular and horizon coordinates.
// Three simultaneous dual directions, direct real synchronous interval Newton
// and certified angular oscillation numbers. Uses libgrproof/Arb.
#include <grproof/arb_core.hpp>
#include <array>
#include <iostream>
#include <utility>
#include <vector>
namespace {
using namespace grproof;
using std::array;
using std::cout;
using std::string;
using std::vector;
using A=Arb;
using C=Acb;
constexpr int scale=4096, dim=4, size=10, cutoff=128;
struct Jet {
    array<C,dim> c{};
    Jet()=default;
    Jet(int n) { c[0]=n; }
    Jet(A a) { c[0]=C(a); }
    Jet(C z) { c[0]=z; }
    Jet(A a,int axis):Jet(a) { c.at(axis)=C(1)/scale; }
    friend Jet operator+(const Jet &x,const Jet &y) {
        Jet z; for(int i=0;i<dim;i++) z.c[i]=x.c[i]+y.c[i]; return z;
    }
    friend Jet operator-(const Jet &x,const Jet &y) {
        Jet z; for(int i=0;i<dim;i++) z.c[i]=x.c[i]-y.c[i]; return z;
    }
    friend Jet operator-(const Jet &x) {
        Jet z; for(int i=0;i<dim;i++) z.c[i]=-x.c[i]; return z;
    }
    friend Jet operator*(const Jet &x,const C &y) {
        Jet z; for(int i=0;i<dim;i++) z.c[i]=x.c[i]*y; return z;
    }
    friend Jet operator*(const Jet &x,int y) { return x*C(y); }
    friend Jet operator*(const Jet &x,const Jet &y) {
        Jet z(x.c[0]*y.c[0]);
        for(int i=1;i<dim;i++) z.c[i]=x.c[0]*y.c[i]+x.c[i]*y.c[0];
        return z;
    }
    friend Jet operator/(const Jet &x,const Jet &y) {
        Jet z(x.c[0]/y.c[0]);
        for(int i=1;i<dim;i++) z.c[i]=(x.c[i]-z.c[0]*y.c[i])/y.c[0];
        return z;
    }
    friend Jet conj(const Jet &x) {
        Jet z; for(int i=0;i<dim;i++) acb_conj(z.c[i].v,x.c[i].v); return z;
    }
    A dualnorm() const {
        A r; for(int i=1;i<dim;i++) r=r+abs(c[i]); return r;
    }
    A norm() const { return upper(abs(c[0])+dualnorm()); }
    Jet pad(A radius) const {
        Jet y;
        for(int i=0;i<dim;i++) y.c[i]=inflate(c[i],upper(radius));
        return y;
    }
};
using J=Jet;
struct Poly {
    array<J,size> p{};
    explicit Poly(std::initializer_list<J> x={}) {
        require(x.size()<=size,"degree");std::copy(x.begin(),x.end(),p.begin());
    }
    J at(int i) const { return i<0 || i>=size ? J() : p[i]; }
    Poly diff() const {
        Poly q; for(int i=1;i<size;i++) q.p[i-1]=p[i]*i; return q;
    }
    Poly shift(const A &x) const {
        Poly q=*this;
        for(int k=size-2;k>=0;k--) for(int j=k;j<size-1;j++)
            q.p[j]=q.p[j]+q.p[j+1]*C(x);
        return q;
    }
    friend Poly operator+(const Poly &x,const Poly &y) {
        Poly z; for(int i=0;i<size;i++) z.p[i]=x.p[i]+y.p[i]; return z;
    }
    friend Poly operator-(const Poly &x,const Poly &y) {
        Poly z; for(int i=0;i<size;i++) z.p[i]=x.p[i]-y.p[i]; return z;
    }
    friend Poly operator*(const Poly &x,const Poly &y) {
        Poly z;
        for(int i=0;i<size;i++) for(int j=0;j<size-i;j++)
            z.p[i+j]=z.p[i+j]+x.p[i]*y.p[j];
        return z;
    }
    friend Poly operator*(const Poly &x,const J &y) {
        Poly z; for(int i=0;i<size;i++) z.p[i]=x.p[i]*y; return z;
    }
};
struct Counter {
    int nodes=0,steps=0,depth=0,segments=0;
    void count(const vector<A> &coeff,A err,A L=0,A R=1,int level=0) {
        require(level<32,"angular subdivision depth");
        depth=std::max(depth,level);
        const int n=static_cast<int>(coeff.size())-1;
        auto at=[&](A t) {
            A y=coeff.back();
            for(int j=n-1;j>=0;j--) y=y*t+coeff[j];
            return inflate(y,err);
        };
        A X=hull(L,R);
        if(at(X).disjoint_from_zero()) { segments++; return; }
        A d;
        for(int j=n;j>0;j--) d=d*X+coeff[j]*j;
        if(inflate(d,err*(n+2)).disjoint_from_zero()) {
            A l=at(L),r=at(R);
            require(l.disjoint_from_zero() && r.disjoint_from_zero(),"node at a cut");
            if(l.is_strictly_negative()!=r.is_strictly_negative()) nodes++;
            segments++; return;
        }
        A M=(L+R)/2;
        count(coeff,err,L,M,level+1);
        count(coeff,err,M,R,level+1);
    }
};
struct Phase {
    A arg;
    int pieces=0;
    void track(const vector<C> &coeff,A err,A L=0,A R=1,int level=0) {
        require(level<32,"radial phase subdivision depth");
        auto at=[&](A t) {
            C y;
            for(auto k=coeff.rbegin();k!=coeff.rend();++k) y=y*C(t)+*k;
            return inflate(y,err);
        };
        C base=at(L);
        if((at(hull(L,R))/base).re()>0) {
            C step=at(R)/base;
            require(step.re()>0,"phase branch");
            A inc;
            acb_arg(inc.v,step.v,precision);
            arg=arg+inc;
            pieces++;
            return;
        }
        A M=(L+R)/2;
        track(coeff,err,L,M,level+1);
        track(coeff,err,M,R,level+1);
    }
};
struct Row {
    J a,b,c;
    J at(int n) const { return (a*n+b)*n+c; }
    A bound() const { return a.norm()+b.norm()/cutoff+c.norm()/(cutoff*cutoff); }
    void multiply(const C &t) { a=a*t;b=b*t;c=c*t; }
};
// For k=2 angular poles, k=1 radial horizon. At ordinary points k=0.
struct ODE {
    Poly P,Q,V;
    std::pair<J,J> solve(int k,int r,bool clear,Counter *count=nullptr,Phase *phase=nullptr) const {
        const A tol("1e-141");
        A x=0;
        J f,df;
        for(int step=0;step<256;step++) {
            if(step) { k=0;r=0; }
            auto p=P.shift(x),q=Q.shift(x),v=V.shift(x);
            array<Row,size> rows;
            for(int j=0;j<size;j++) {
                int t=r-j;
                J a=p.at(j+k),b=q.at(j+k-1),c=v.at(j+k-2);
                rows[j]={a,a*(2*t-1)+b,a*(t*(t-1))+b*t+c};
            }
            const auto &d=rows[0];
            A bottom=abs(d.a.c[0])-d.a.dualnorm()-d.b.norm()/cutoff-d.c.norm()/(cutoff*cutoff);
            require(bottom>0,"tail diagonal");
            array<A,size> bounds;
            for(int j=1;j<size;j++) bounds[j]=rows[j].bound();
            A h=1-x;
            int cuts=0;
            while(true) {
                A top;
                for(int j=size-1;j>0;j--) top=(top+bounds[j])*2*h;
                if(bottom>top) break;
                require(++cuts<50,"step cuts");
                h=h/2;
            }
            A powerh=1;
            for(int j=1;j<size;j++) {
                powerh=powerh*h;
                rows[j].multiply(C(powerh));
            }
            array<J,size> z{};
            z[0]=step ? f : J(1);
            int first=1;
            if(step) {
                z[1]=df*C(h);
                first=2;
            } else if(clear) {
                J d1=d.at(1),d2=d.at(2),u=rows[1].at(1),v1=rows[1].at(2),w=rows[2].at(2);
                z[0]=d1*d2; z[1]=-u*d2; z[2]=v1*u-w*d1;
                require(d1.c[0].disjoint_from_zero() && z[2].c[0].disjoint_from_zero(),"cleared pole");
                first=3;
            }
            J sum,der;
            vector<A> coeff; vector<C> trace;
            for(int i=0;i<first;i++) {
                sum=sum+z[i];der=der+z[i]*(i+r);
                if(count) coeff.push_back(z[i].c[0].re());
                if(phase) trace.push_back(z[i].c[0]);
            }
            for(int n=first;;n++) {
                J tail;
                for(int j=1;j<=std::min(n,size-1);j++)
                    tail=tail+rows[j].at(n)*z[(n-j)%size];
                J next=-tail/d.at(n);
                z[n%size]=next;
                sum=sum+next;
                der=der+next*(n+r);
                if(count) coeff.push_back(next.c[0].re());
                if(phase) trace.push_back(next.c[0]);
                if(n>=cutoff && n%16==0) {
                    A e;
                    for(const auto &u:z) e=e+u.norm();
                    e=upper(e);
                    if(e<tol || n==576) {
                        if(count) {
                            count->steps++;
                            count->count(coeff,e);
                        }
                        if(phase) phase->track(trace,e);
                        auto factor=power(h,r);
                        f=sum.pad(e)*C(factor);
                        df=der.pad(e*(n+r+2))*C(factor/h);
                        break;
                    }
                }
            }
            if(!cuts) return {f,df};
            x=x+h;
        }
        throw std::runtime_error("ODE steps");
    }
};
const Precision bits(896);
const A R=A(3)/5;
const A q=A(9)/25;
// Integral of w R (1+x) / [q+q x+(q+b)x^2-(a^2/q)x^3] over 0 <= x <= 1.
A phase_offset(A a,A w) {
    A b=1+a*a,v=a*a/q;
    A sum, h=A(1)/256;
    for(int i=0;i<128;i++) {
        A c=(2*i+1)*h;
        A d0=q+c*(q+c*(q+b-c*v));
        A d1=h*(q+c*(2*(q+b)-3*c*v));
        A d2=h*h*(q+b-3*c*v),d3=-h*h*h*v;
        require(d0>2*abs(d1)+4*abs(d2)+8*abs(d3),"phase tail");
        A z0=(1+c)/d0,z1=(h-d1*z0)/d0,z2=-(d1*z1+d2*z0)/d0;
        A integral=z0+z2/3;
        for(int n=3;n<=80;n++) {
            A z=-(d1*z2+d2*z1+d3*z0)/d0;
            if(n%2==0) integral=integral+z/(n+1);
            z0=z1;z1=z2;z2=z;
        }
        sum=sum+2*h*inflate(integral,upper(abs(z0)+abs(z1)+abs(z2)));
    }
    return sum*w*R;
}
struct Data {
    J ang,sync,pair;
    Counter cnt;
    Phase phase;
    C dlog;
};
Data eval(int m,A a0,A l0,bool proof,bool only_angle=false,bool only_radial=false) {
    A nu0=m*a0*(1+q)/(q+a0*a0);
    J nu(nu0,1),l(l0,2),a(a0,3);
    J w=nu-a*m,aa=a*a,b=1+aa,j=(1-aa)*m-a*w,L=l+b;
    J I(C(0,1)),aW=a*w;
    Poly x{1,-1},x2=x*x;
    Data out;
    auto angle=[&](int side) {
        Poly u=x*side;
        Poly B=Poly{0,2,-1}*(Poly{1}-x2*aa);
        Poly F=Poly{(1-aa)*m}-Poly{0,2,-1}*aW-B.diff()*side;
        ODE polar{B*B,B*B.diff(),B*(Poly{L}+u*(aW*8)+B.diff().diff()*J(A(3)/2))-F*F};
        return polar.solve(2,m/2-side,false,proof ? &out.cnt : nullptr);
    };
    if(!only_radial) {
        auto [S,Sp]=angle(1);
        auto [T,Tp]=angle(-1);
        out.ang=Sp*T+S*Tp;
    }
    if(only_angle) return out;
    J ratio=aa/J(q);
    Poly P=Poly{J(q)}+x2*b-x2*x*(J(q)+b+ratio)+x2*x2*ratio;
    Poly W=(Poly{w}-x2*(a*j/J(q)))*(I*J(R));
    auto radial=[&](int s) {
        ODE ode{P,P.diff()*(1+s)-W*2,P.diff().diff()*J(A(3+s)/2)-W.diff()*(1+2*s)-Poly{L}};
        return ode.solve(1,0,s==-2,nullptr,proof && s==2 ? &out.phase : nullptr);
    };
    auto [y,yp]=radial(2);
    out.sync=conj(y)*yp;
    if(proof) {
        out.dlog=-C(R)*yp.c[0]/y.c[0]+C(0,1)*w.c[0];
        auto [p,pp]=radial(-2);
        out.pair=yp*p+y*pp-I*2*w*y*p/J(R);
    }
    return out;
}
void certify(int m,int j,int sign,string aSeed,string lSeed) {
    A a(aSeed),l(lSeed),r("1e-65");
    require(m>=8 && m<=16 && m%2==0 && (j==0 || j==1) && (sign==1 || sign==-1 || sign==0),"case");
    if(!sign) {
        for(int i=0;i<12;i++) {
            auto col=eval(m,a,l,false,true).ang;
            A delta=col.c[0].re()/(scale*col.c[2].re());
            l=mid(l-delta);
            if(abs(delta)<A("1e-75")) break;
        }
    }
    A X=sign?inflate(a,r):a,Y=inflate(l,r);
    require((sign ? X>q : X>0) && X<1 && q*(1+3*q)>X*X*(1-q),"geometry");
    auto ctr=eval(m,a,l,false,!sign);
    auto F=eval(m,X,Y,true);
    require(F.cnt.nodes==j,"Sturm index");
    auto [f,g,H,cnt,phase,dlog]=F;
    A dn=m*(1+q)*(q-X*X)/power(q+X*X,2);
    auto da=[&](const J &x){return (x.c[3].re()+dn*x.c[1].re())*scale;};
    auto dl=[&](const J &x){return x.c[2].re()*scale;};
    A det=sign ? da(f)*dl(g)-dl(f)*da(g) : dl(f);
    A u=ctr.ang.c[0].re(),v=ctr.sync.c[0].re();
    A ca=sign ? (dl(f)*v-dl(g)*u)/det : A(0),cl=sign ? (da(g)*u-da(f)*v)/det : -u/det;
    A margin=(abs(ca)+abs(cl))/r;
    C d=f.c[1]*H.c[2]-f.c[2]*H.c[1];
    C vel=sign ? (f.c[2]*H.c[3]-f.c[3]*H.c[2])/d : C(0);
    auto print=[&](const string &name,A value){cout<<name<<" "<<value.str(84)<<"\n";};
    cout<<"input "<<m<<" "<<j<<" "<<sign<<" "<<aSeed<<" "<<lSeed<<"\n";
    cout<<"angular steps "<<cnt.steps<<" pieces "<<cnt.segments<<" max_depth "<<cnt.depth<<" nodes "<<cnt.nodes<<"\n";
    print("a",X);print("lambda",Y);
    print("nu",m*X*(1+q)/(q+X*X));
    print("det_real",det);
    if(sign) print("det_complex_abs",abs(d)*(scale*scale));
    print("sum_over_radius",margin);
    if(sign) print("slope",vel.im());
    A w=m*X*(1-X*X)/(q+X*X);
    A phi=phase_offset(X,w);
    cout<<"phase_pieces "<<phase.pieces<<"\n";
    print("arg_y",phase.arg);print("phi",phi);print("arg_v",phase.arg-phi);
    print("Re_vz_over_v",dlog.re());print("Im_vz_over_v",dlog.im());
    require(dlog.im()<0,"negative imaginary current");
    require(f.c[0].contains_zero() && (sign ? (g.c[0].re().contains_zero() && H.c[0].contains_zero()) : dlog.re().disjoint_from_zero()),"residual");
    require(margin<1,"interval Newton");
    require(!sign || vel.im()*sign>0,"wrong crossing sign");
    if(aSeed==".992899433997") {
        require(m==16 && abs(Y)<7,"candidate");
        A ra("1e-12"),rl("5e-8");
        A B=inflate(a,ra),L=inflate(Y,rl);
        auto wide=eval(m,B,L,false,false,true).sync;
        A slopeA=scale*(wide.c[3].re()+m*(1+q)*(q-B*B)/power(q+B*B,2)*wide.c[1].re());
        A range=inflate(g.c[0].re(),upper(ra*abs(slopeA)+rl*abs(dl(wide))));
        print("window_a",B);print("window_lambda",L);
        print("window_mismatch",range);
        require(range.disjoint_from_zero(),"candidate exclusion");
    }
    cout<<"PASS\n";
}
} // namespace
int main(int argc,char **argv) {
    if(argc!=6) return 2;
    try {
        Precision p(896);
        certify(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),argv[4],argv[5]);
    } catch(const std::exception &ex) {
        std::cerr<<ex.what()<<"\n";
        return 1;
    }
    return 0;
}
