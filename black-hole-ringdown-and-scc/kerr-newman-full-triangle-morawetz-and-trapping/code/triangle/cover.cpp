// Independent Arb implementation of the scaled current. C++17, FLINT 3.
// Every leaf is tested against 27 / 10000000 in ball arithmetic.
#include <flint/arb.h>
#include <flint/flint.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <vector>
using namespace std;
static slong bits;
static int control;
struct Wide {};
struct B {
    arb_t t;
    B(long a=0){arb_init(t);arb_set_si(t,a);}
    B(const B& a){arb_init(t);arb_set(t,a.t);}
    B(B&& a) noexcept {arb_init(t);arb_swap(t,a.t);}
    ~B(){arb_clear(t);}
    B& operator=(B a){arb_swap(t,a.t);return *this;}
    friend B operator+(const B&a,const B&b){B z;arb_add(z.t,a.t,b.t,bits);return z;}
    friend B operator-(const B&a,const B&b){B z;arb_sub(z.t,a.t,b.t,bits);return z;}
    friend B operator-(const B&a){B z;arb_neg(z.t,a.t);return z;}
    friend B operator*(const B&a,const B&b){B z;arb_mul(z.t,a.t,b.t,bits);return z;}
    friend B operator/(const B&a,const B&b){
        if(arb_contains_zero(b.t))throw Wide{};
        B z;arb_div(z.t,a.t,b.t,bits);return z;
    }
    friend B root(const B&a){if(!arb_is_positive(a.t))throw Wide{};B z;arb_sqrt(z.t,a.t,bits);return z;}
    B mid()const{B z;arb_get_mid_arb(z.t,t);return z;}
    B rad()const{B z;arb_get_abs_ubound_arf(arb_midref(z.t),t,bits);return z;}
    B sym()const{B z;arb_add_error(z.t,t);return z;}
    B lower()const{B z;arb_get_lbound_arf(arb_midref(z.t),t,bits);return z;}
    bool pos()const{return arb_is_finite(t)&&arb_is_positive(t);}
    bool nn()const{return arb_is_finite(t)&&arb_is_nonnegative(t);}
    string str()const{char*p=arb_get_str(t,35,0);string s(p);flint_free(p);return s;}
};
template<class T> T sq(const T&x){return x*x;}
// c + g.u + r, u in [-1,1]^3. r is a signed interval.
struct F {
    B c,g[3],r;
    F(long v=0):c(v){}
    F(B v):c(v){}
    B err()const{return (g[0].rad()+g[1].rad()+g[2].rad()).sym()+r;}
    B range()const{return c+err();}
    B low()const{return (c-g[0].rad()-g[1].rad()-g[2].rad()+r).lower();}
    friend F operator+(const F&a,const F&b){
        F z(a.c+b.c);for(int i=0;i<3;i++)z.g[i]=a.g[i]+b.g[i];z.r=a.r+b.r;return z;
    }
    friend F operator-(const F&a){
        F z(-a.c);for(int i=0;i<3;i++)z.g[i]=-a.g[i];z.r=-a.r;return z;
    }
    friend F operator-(const F&a,const F&b){return a+(-b);}
    friend F operator*(const F&a,const F&b){
        F z(a.c*b.c);for(int i=0;i<3;i++)z.g[i]=a.g[i]*b.c+a.c*b.g[i];
        z.r=a.c*b.r+b.c*a.r+a.err()*b.err();return z;
    }
    friend F inv(const F&a){
        B d=a.err(),y=a.c+d;if(!y.pos())throw Wide{};
        B p=1/a.c;
        F z(p);for(int i=0;i<3;i++)z.g[i]=-sq(p)*a.g[i];
        z.r=sq(p)*(d*d/y-a.r);return z;
    }
    friend F root(const F&a){
        B d=a.err(),p=root(a.c),q=root(a.c+d);
        F z(p);for(int i=0;i<3;i++)z.g[i]=a.g[i]/(2*p);
        z.r=(a.r-d*d/sq(p+q))/(2*p);return z;
    }
    friend F operator/(const F&a,const F&b){return a*inv(b);}
};
// Jets in log(x), slots store value, first derivative, HALF second derivative.
struct J {
    F v,d,t;
    J(long x=0):v(x){}
    J(F x,F y=0,F z=0):v(x),d(y),t(z){}
    friend J operator+(const J&a,const J&b){return {a.v+b.v,a.d+b.d,a.t+b.t};}
    friend J operator-(const J&a){return {-a.v,-a.d,-a.t};}
    friend J operator-(const J&a,const J&b){return a+(-b);}
    friend J operator*(const J&a,const J&b){
        return {a.v*b.v,a.d*b.v+a.v*b.d,a.t*b.v+a.d*b.d+a.v*b.t};
    }
    friend J inv(const J&a){
        F p=inv(a.v),q=-a.d*p;
        return {p,q*p,(sq(q)-a.t*p)*p};
    }
    friend J operator/(const J&a,const J&b){return a*inv(b);}
    J dot()const{return {d,2*t,0};} // valid through slot one
};
J expjet(F a,int sign){return {a,sign*a,a/2};}
F centre(const F&D,const F&k){
    B d=D.c,m=k.c,c=B(3)/2;
    for(int i=0;i<11;++i){
        B p=1+d+d*m*(1+c);
        c=(c-(c*c*p-4)/(2*c*p+c*c*d*m)).mid();
    }
    B dx=2*c*(1+d)+m*d*c*(3*c+2);
    F T=F(c)-(sq(c)*(1+m*(1+c))/dx)*(D-F(d))-(sq(c)*d*(1+c)/dx)*(k-F(m));
    // Exact divided difference between T and the actual root L in [1,2].
    // No assumption on Newton convergence or the location of T in [1,2].
    B u=T.range(),L=B(3)/2+(B(1)/2).sym(),kd=(D*k).range();
    B slope=(1+D.range()+kd)*(u+L)+kd*(u*u+u*L+L*L);
    if(!slope.pos())throw Wide{};
    T.r=T.r-((1+D+D*k*(1+T))*sq(T)-4).range()/slope;
    return T;
}
struct Data {F base,g,fac,A,H,n,q,Z;};
Data density(int reg,const array<F,3>&a){
    const bool inner=reg==0;
    F D,k,fac;
    J x,eta,X,Y,z,v;
    if(inner){x=expjet(a[0],1);D=a[1];k=a[2];X=D*x;fac=D;}
    if(reg==1){eta=expjet(a[0],-1);X=expjet(a[1],1);k=a[2];D=a[0]*a[1];Y=k*X;fac=a[1];}
    if(reg==2){z=expjet(a[0],-1);D=a[1];Y=expjet(a[2],1);k=a[0]*a[2];eta=D*z;fac=1;}
    if(reg==3){v=expjet(a[0],-1);D=a[1];k=a[2];z=k*v;eta=D*z;fac=1;}
    F q=1-D,c=centre(D,k),kap=D*k,B0=2*(1+D),amp=q*(1-k);
    F e=F(control==2?9:8)/(3+root(9+16*q)),ee=2*sq(e)/(e+4),n=(3+q*e)/2;
    // Rho, U, Zdot and Gdot are divided by x on patch I.
    J U,rho,Z,Zdot,L,G,gbar,p,T,spin;
    F gamma,alpha;
    if(inner){
        J R=kap*sq(x)+B0*x+4;
        rho=(2*kap*x+B0)/R;U=inv(x+2);
        J j=inv(x+c);Z=(x-c)*j;Zdot=2*c*sq(j);L=(x+3*c)*j;
        J W=inv(2+D*(x-c)*Z);G=amp*W;gbar=-D*amp*L*sq(W);
        T=inv(X+2);spin=U*(ee+e*x)*T;
        p=U*(x*(2*sq(X)+7*X+sq(3-D))-4*D)*sq(T);
        F l=x.v+c;
        alpha=U.v*(l*(2*kap*sq(x.v)+8*l/sq(c))*U.v/R.v+x.v*gbar.v);
        gamma=R.v*L.v*sq(W.v)/4;
    }else{
        U=inv(1+2*eta);
        if(reg==3)rho=(2+B0*v)/(1+v*(B0+4*eta));
        else rho=(2*Y+B0)/(Y+B0+4*eta);
        J b=c*eta,j=inv(1+b);
        Z=(1-b)*j;Zdot=2*b*sq(j);L=(1+3*b)*j;
        if(reg==1){
            J W=inv(2+X*(1-b)*Z);G=amp*W;gbar=-amp*X*L*sq(W);
            T=inv(X+2);spin=U*(e+ee*eta)*T;
            p=U*(2*sq(X)+7*X+sq(3-D)-4*D*eta)*sq(T);
            gamma=(Y.v+B0+4*eta.v)*L.v*sq(W.v)/4;
        }else{
            J W=inv(2*z+(1-b)*Z);G=amp*z*W;gbar=-amp*z*L*sq(W);
            J j2=inv(1+2*z);T=z*j2;spin=U*(e+ee*D*z)*j2;
            p=U*(2+7*z+(sq(3-D)-4*D*eta)*sq(z))*sq(j2);
            // Drop Y+4 eta >= 0 in the frequency coefficient.
            gamma=B0*L.v*sq(W.v)/4;
        }
        alpha=U.v*((rho.v-2*eta.v*U.v)/Z.v+gbar.v);
    }
    F C=F(control==1?-1:2)/5;
    J unit=inner?x:J(1),Gd=Z*gbar,facG=1+amp/2-G,FZ=(1+C*Z)*facG,f=Z*FZ;
    J fd=(1+2*C*Z)*Zdot*facG-Z*(1+C*Z)*Gd;
    J lN=U/2+rho/4, t=fd+f*Gd;
    auto d=[inner](const J&j){return inner?j.dot()+j:j.dot();};
    J pot=d(lN)+unit*lN*(lN-rho/2)+U*(2-q*e*T+p);
    J w=d(t)-unit*rho*t/2;
    F mult=unit.v*(rho.v+Gd.v);
    F base=f.v*(mult*pot.v-d(pot).v)+(unit.v*rho.v*w.v-d(w).v)/2;
    F g=FZ.v*(mult*spin.v-spin.d-(reg<=1?spin.v:F(0)));
    return {base,g,fac,FZ.v*alpha,FZ.v*gamma,n,q,Z.v};
}
// Sufficient tests for BOTH signs at once. F.lo bounds use no floating conversion.
B check(const Data&d){
    auto [base,g,l,A,H,n,q,Z]=d;
    if(!A.low().pos()||!H.low().pos())throw Wide{};
    F b=Z*l*g;
    B m=b.range().rad(),threshold=B(27)/10000000;
    F edge=base-F(m)*n;
    if(b.low().nn())edge=base-b*n;
    else if((-b).low().nn())edge=base+b*n;
    B best(100000);
    for(int freq=0;freq<2;++freq){
        F mu=freq?sq(Z*l)*H:sq(Z)*A;
        F loss=q*sq(g)/4*(freq?inv(H):sq(l)/A);
        B bound=(edge-loss).low();
        if(!(bound-threshold).pos()){
            if((2*n.low()*mu.low()-m*q.range().rad()).nn() && mu.low().nn())
                bound=edge.low();
            else if(q.low().pos())bound=(base-loss-mu*sq(n)/q).low();
        }
        if(!(bound-threshold).pos())throw Wide{};
        if(arb_lt(bound.t,best.t))best=bound;
    }
    return best;
}
struct Cell {long i[3],n[3];};
struct Counts {
    long tested=0,accepted=0,outside=0,failed=0,face=0;
    int depth=0;
    B minimum=100000;
    string tree;
};
const int widths[4][3]={{8,1,1},{-8,8,1},{-8,1,4},{-4,1,1}};
void visit(int r,Cell c,int depth,Counts&s){
    // Exact integer face exclusion in IIIb. IIIa implies k<=1/2.
    if(r==3 && 2*c.i[0]*c.i[2]>c.n[0]*c.n[2]){
        ++s.outside;s.tree+='O';return;
    }
    s.depth=max(s.depth,depth);
    ++s.tested;
    try{
        array<F,3>a;
        for(int j=0;j<3;++j){
            int w=widths[r][j];B rad=(w>0?B(w):B(1)/(-w))/(2*c.n[j]);
            a[j].c=(2*c.i[j]+1)*rad;a[j].g[j]=rad;
        }
        B result=check(density(r,a));
        const long lower[4]={404,51900,63700000,112900000};
        if(!(result*100000000-B(lower[r])).pos())std::exit(76);
        if(arb_lt(result.t,s.minimum.t))s.minimum=result;
        ++s.accepted;s.tree+='A';
        if(c.i[1]==0||(r==1&&c.i[0]==0))++s.face;
        return;
    } catch(const Wide&){}
    if(depth>=21){++s.failed;s.tree+='F';return;}
    int j=0;
    for(int i=1;i<3;i++)if(c.n[i]*(r==0&&j==0?2:1)<c.n[j])j=i;
    s.tree+=char('0'+j);
    c.i[j]*=2;c.n[j]*=2;visit(r,c,depth+1,s);
    ++c.i[j];visit(r,c,depth+1,s);
}
int main(int argc,char**argv){
    if(argc!=4)return 2;
    bits=stoi(argv[1]);int threads=stoi(argv[2]);control=stoi(argv[3]);
    if((bits!=256&&bits!=512)||threads<1||threads>4)return 2;
    flint_set_num_threads(1);
    cout<<"FLINT "<<flint_version<<" bits="<<bits<<" total_threads="<<threads<<" control="<<control<<endl;
    if(control==3){
        // Rational interior points for the separate uncompactified check.
        int r;long a,b,c,d,e,f;
        while(cin>>r>>a>>b>>c>>d>>e>>f){
            auto t=density(r,{F(B(a)/b),F(B(c)/d),F(B(e)/f)});
            for(F u:{t.base,t.g,t.fac,t.A,t.H,t.n,t.q,t.Z})
                cout<<u.range().str()<<"|";
            cout<<"\n";
        }
        return 0;
    }
    if(control){
        // A single failing point is enough to reject a mutated certificate.
        for(int i=0;i<=64;++i)for(int j=0;j<=8;++j)for(int l=0;l<=8;++l){
            array<F,3>a{F(B(i)/8),F(B(j)/8),F(B(l)/8)};
            try{auto d=density(0,a);
                if(control==2){F e=F(9)/(3+root(9+16*d.q));if((d.q*sq(e)+3*e-4).low().pos()){
                    cout<<"REJECT e equation, x="<<i<<"/8 D="<<j<<"/8 k="<<l<<"/8\n";return 0;}}
                if((-d.base).low().pos()){cout<<"REJECT g0 negative x="<<i<<"/8 D="<<j<<"/8 k="<<l<<"/8\n";return 0;}
                F b=d.Z*d.fac*d.g*d.n;
                if((b-d.base).low().pos()||(-b-d.base).low().pos()){
                    cout<<"REJECT endpoint x="<<i<<"/8 D="<<j<<"/8 k="<<l<<"/8\n";return 0;}
            }catch(const Wide&){}
        }
        return 3;
    }
    // Sixteen equal subintervals per axis give a dyadic starting mesh.
    constexpr int N=16,JOBS=N*N*N;
    vector<Counts> out(4*JOBS);atomic<int> next(0);
    auto worker=[&](){for(;;){int j=next++;if(j>=4*JOBS)break;
        Cell c{{j/N/N%N,j/N%N,j%N},{N,N,N}};visit(j/JOBS,c,0,out[j]);}};
    vector<thread> children;
    for(int i=1;i<threads;i++)children.emplace_back(worker);
    worker();for(auto&t:children)t.join();
    ofstream trace("tree"+to_string(bits)+".txt");
    long accepted=0,failed=0;
    for(int r=0;r<4;++r){
        Counts t;
        for(int i=0;i<JOBS;++i){
            auto&x=out[r*JOBS+i];trace<<r<<" "<<i<<" "<<x.tree<<"\n";
            t.tested+=x.tested;t.accepted+=x.accepted;t.outside+=x.outside;
            t.failed+=x.failed;t.depth=max(t.depth,x.depth);t.face+=x.face;
            if(arb_lt(x.minimum.t,t.minimum.t))t.minimum=x.minimum;
        }
        if(t.tested+JOBS!=2*(t.accepted+t.failed)+t.outside)return 4;
        cout<<"region="<<r<<" tested="<<t.tested<<" accepted="<<t.accepted<<" outside="<<t.outside
            <<" failed="<<t.failed<<" maxDepth="<<t.depth<<" D0="<<t.face<<" min="<<t.minimum.str()<<endl;
        accepted+=t.accepted;failed+=t.failed;
    }
    trace.close();if(!trace)return 5;
    cout<<"accepted="<<accepted<<" failed="<<failed<<" lower_target=27/10000000\n";
    return (failed||accepted<19020)?1:0;
}
