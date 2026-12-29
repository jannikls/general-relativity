#include "arb_core.hpp"
#include <iostream>
using namespace ball;
using A=Arb;
using V=std::vector<A>;

void addmul(A& c,const A& a,const A& b){
    arb_addmul(c.v,a.v,b.v,precision);
}
A dot(const V& a,const V& b,int n){
    A c;
    for(int i=0;i<=n;++i) addmul(c,a[i],b[n-i]);
    return c;
}
struct State {A r,q,v;};
A rad(const A& q);
State step(State x, int sign, A h, A B, int N){
    auto [r,q,v]=x;
    bool center=arb_is_zero(r.v);
    A inv=center?A(0):1/r;
    A M=upper(abs(q)*A("1.2")+abs(v)*B/2);
    A ratio=B*inv;
    {
        require(h>0 && h<B && abs(q)<M && abs(v)*B<M,"step init");
        require(ratio+B*B*(1+ratio)*(1+M*M)/2<1,"Taylor induction");
    }
    V t(N+1),sq(N),f(N);
    t[0]=q;t[1]=v;
    for(int n=0;n<N-1;++n){
        sq[n]=dot(t,t,n);
        f[n]=sign*(t[n]-dot(t,sq,n));
        if(center) t[n+2]=f[n]/((n+2)*(n+3));
        else t[n+2]=(f[n]+(n?inv*f[n-1]:A(0)))/((n+1)*(n+2))-t[n+1]*inv;
    }
    A Q=t[N],D=0,b=abs(t[N]);
    for(int n=N-1;n>=0;--n){
        D=D*h+Q;Q=Q*h+t[n];
        if(n) b=b*h+abs(t[n]);
    }
    A z=h/B,u=1/(1-z),err=M*power(z,N+1)*u;
    if(sign>0){
        A width=0;
        for(int j=N;j>=0;--j)width=h*width+rad(t[j]);
        require(2*(width+err)<A("1e-51"),"uniform enclosure");
    }
    require(q>b*h+err,"positivity");
    return {r+h,inflate(Q,err),inflate(D,err*(N+u)/h)};
}
State march(A q,int R,int N){
    State x=step({0,q,0},1,A(1)/16,A(1)/4,N);
    for(int j=0;j<8;++j)x=step(x,1,A(1)/128,A(5)/128,N);
    for(int j=8;j<R*64;){
        int l=j<32?1:j<64?2:j<128?4:8;
        A h=A(l)/64;
        x=step(x,1,h,5*h,N);
        j+=l;
    }
    return x;
}
A robin(State x){
    return (x.r+1)*x.q+x.r*x.v;
}
A rad(const A& q){ A e; arb_get_rad_arb(e.v,q.v);return e; }
A seed(){return A("4.33738767997699435652210917384176146574528408297078576276188255841594736439934080342275");}
A initial(int side){
    A e("1e-82");
    return side?seed()+side*e:inflate(seed(),e);
}
void ground(int side){
    State x=march(initial(side),48,186);
    A a=x.r*x.q;
    require(a>0 && a<A("1e-20"),"exterior data");
    require(rad(a)<A("1e-52"),"endpoint");
    if(side<0)require(robin(x)>A("1e-63"),"left");
    if(side>0)require(robin(x)<0,"right");
}
A location(){
    State x{0,initial(0),0};
    x=step(x,-1,A(1)/16,A(1)/4,180);
    for(int j=0;j<8;++j)x=step(x,-1,A(1)/128,A(5)/128,180);
    for(int j=0;j<12;++j) x=step(x,-1,A(1)/64,A(5)/64,180);
    for(int i=0;i<1300;++i){
        if(x.q>A("1e26")){
            A w=x.v/x.q-x.q/sqrt(A(2));
            require(abs(w)<4 && x.r>A("0.6"),"blowup cone");
            return x.r+1/(x.q/sqrt(A(2))+hull(A(-4),A(4)));
        }
        A B=mid(A("0.55")/x.q);
        x=step(x,-1,B/5,B,180);
    }
    throw std::domain_error("imaginary continuation");
}
// Cosine polynomials with an additional error in the full Wiener algebra.
constexpr int modes=32;
struct Trig {
    std::array<A,modes+1> x;
    A err,norm;
    void finish(){
        norm=0;
        for(auto& c:x){err=err+rad(c); c=mid(c); norm=norm+abs(c);}
        err=upper(err);norm=upper(norm);
    }
    A size()const{return norm+err;}
};
using Series=std::vector<Trig>;
Trig combine(const Trig& u,A b,const Trig& v,A c){
    Trig w;
    for(int i=0;i<=modes;++i)w.x[i]=b*u.x[i]+c*v.x[i];
    w.err=abs(b)*u.err+abs(c)*v.err;
    w.finish();return w;
}
void accumulate(Trig& out,const Trig& u,const Trig& v,const A& weight){
    A w=abs(weight);
    A cost=w*u.size()*v.size();
    if(cost<A("1e-49")){out.err=out.err+cost;return;}
    out.err=out.err+w*(u.err*v.size()+u.norm*v.err);
    for(int i=0;i<=modes;++i){
        if(arb_is_zero(u.x[i].v))continue;
        A f=u.x[i]*weight/2;
        for(int j=0;j<=modes;++j){
            if(arb_is_zero(v.x[j].v))continue;
            A p=f*v.x[j];
            out.x[std::abs(i-j)]=out.x[std::abs(i-j)]+p;
            if(i+j<=modes)out.x[i+j]=out.x[i+j]+p;
            else out.err=out.err+abs(p);
        }
    }
}
Trig prod(const Trig& u,const Trig& v){
    Trig t;accumulate(t,u,v,1);t.finish();return t;
}
struct Inner{
    int m,N;
    A b,c,k,a,d,s;
    Series H,Q,M,L,W,VV;
    Trig e;
    V fact;
    Inner(int mode,int length): m(mode),N(length), b(m==3?A(0):A(3)/2),
        c(m==3?A(1):-A(1)/2),k(sqrt(A(m*m-1))),a(k/2),d(m==3?8:1),s(a*a),
        H(N+2),Q(N+2),M(N+2),L(N+2),W(N+2),VV(N+2),fact(2*N+8){
        e.x[m]=2;e.finish();
        fact[0]=1;
        for(int j=1;j<int(fact.size());++j)fact[j]=fact[j-1]*j;
    }
    A beta(int i,int j)const{return a*fact[i]*fact[j]/fact[i+j+1];}
    Trig conv(const Series& u,const Series& v,int j)const{
        Trig t;
        for(int i=0;i<j;++i){
            int l=j-1-i;
            if(&u==&v && i>l)break;
            accumulate(t,u[i],v[l],beta(i,l)*((&u==&v && i!=l)?2:1));
        }
        t.finish();return t;
    }
    Trig force(int j){
        Q[j]=conv(H,H,j);
        return combine(Q[j],b,conv(H,Q,j),c);
    }
    void regular(int j){
        Trig f=force(j);
        if(j>=2)f=combine(f,1,H[j-2],-s);
        f.x[1]=0;
        for(int n=0;n<=modes;++n)if(n!=1) f.x[n]=f.x[n]/(1-n*n);
        f.err=f.err/d;
        f.finish();H[j]=f;
    }
    void lower_half(){
        H[0].x[1]=sqrt(2/(5*b*b/6+3*c/4));H[0].finish();
        regular(1);
        for(int j=2;j<N;j+=2){
            regular(j);
            regular(j+1);
            Trig f=force(j+2);
            A div=s*(1-A(6)/((j+1)*(j+2)));
            H[j].x[1]=f.x[1]/div;
            H[j].err=H[j].err+f.err/div;
            H[j].finish();
            regular(j+1);
        }
        for(int j=0;j<N;++j)M[j]=combine(H[j],2*b,Q[j],3*c);
    }
    void adjoint(){
        // Bound each coefficient of inverse diagonal off the target by
        // (j+1) eta^j / min |m^2-n^2|, factoring the two roots.
        A eta=A(4)/5,minD=m==3?8:3;
        require(a<eta*(sqrt(A((m+(m==3?2:1))*(m+(m==3?2:1))-1))-k),"next threshold");
        A acc=0,buf=0;
        for(int j=0;j<N-1;++j){
            W[j]=combine(prod(M[j],e),1,conv(M,L,j),1);
            Trig rhs=W[j];
            if(j)rhs=combine(rhs,1,L[j-1],2*k*a);
            if(j>=2)rhs=combine(rhs,1,L[j-2],-s);
            Trig r;
            for(int n=0;n<=modes;++n)if(n!=m)
                r.x[n]=mid(rhs.x[n]/(m*m-n*n));
            // Residual against polynomial centers only. Propagate W errors just once.
            A err=W[j].err;
            for(int n=0;n<=modes;++n)if(n!=m){
                A z=W[j].x[n]-(m*m-n*n)*r.x[n];
                if(j)z=z+2*k*a*L[j-1].x[n];
                if(j>=2)z=z-s*L[j-2].x[n];
                err=err+abs(z);
            }
            acc=upper(err/minD+eta*acc);buf=upper(acc+eta*buf);
            r.err=buf;r.finish();
            L[j]=r;
            Trig next=combine(prod(M[j+1],e),1,conv(M,L,j+1),1);
            A w=inflate(next.x[m],next.err);
            if(j)w=w-s*inflate(L[j-1].x[m],L[j-1].err);
            L[j].x[m]=-w/(2*k*a);
            L[j].finish();
        }
    }
    A norm(const Series& u,int len)const{
        A h=0;
        for(int i=0;i<len;++i)h=h+u[i].size();
        return upper(h);
    }
    A spill(const Series& u,const Series& v,int len)const{
        A r=0;
        for(int i=0;i<len;++i)for(int j=len-1-i;j<len;++j)
            r=r+beta(i,j)*u[i].size()*v[j].size();
        return upper(r);
    }
    std::array<A,4> tails(){
        int J=N-1;
        A h=norm(H,N),q=norm(Q,N),l=norm(L,J),t=A("1e-39");
        A aN=a/N;
        A dq=spill(H,H,N)+aN*t*(2*h+t);
        A df=b*dq+abs(c)*(spill(H,Q,N)+aN*(h*dq+t*(q+dq)));
        A lipQ=aN*2*(h+t),lipF=b*lipQ+abs(c)*aN*(q+dq+(h+t)*lipQ);
        A th=s/d*(t+H[N-1].size()+H[N-2].size())+(1/d+1/s)*df;
        require(th<t && s/d+(1/d+1/s)*lipF<1,"H fixed point");
        A dm=M[J].size()+2*b*t+3*abs(c)*dq;
        A u=norm(M,J),v("1e-36");
        A dw=2*dm+spill(M,L,J)+a/J*(dm*l+(u+dm)*v);
        // Off-diagonal inverse norm <= 2 on l1, from distances to the two roots.
        A next=sqrt(A((m+(m==3?2:1))*(m+(m==3?2:1))-1));
        require((next-k-a)*(next+k-a)>A(1)/2 && s>A(1)/2,"inverse norm");
        A bd=2*k*a*L[J-1].size()+s*(L[J-2].size()+L[J-1].size());
        A tl=2*(dw+bd)+(dw+s*L[J-1].size())/(2*k*a-s);
        require(tl<v && (2+1/(2*k*a-s))*(u+dm)*a/J<1,"L fixed point");
        for(int j=0;j<J;++j)
            VV[j]=combine(L[j],b,combine(prod(H[j],e),1,conv(H,L,j),1),c);
        A dh=t+H[J].size();
        A dv=b*v+abs(c)*(2*dh+spill(H,L,J)+a/J*(dh*l+(h+t)*v));
        return {t,dq,v,dv};
    }
    // Write P(1-u) as a sum of T_l(1-2u), with a uniform remainder.
    struct Poly { Series coeff; A err,bound; };
    Poly compress(const Series& f,int len,A tail,int D){
        Series g(D+1);
        A err=tail;
        for(int j=0;j<len;++j){
            A w=fact[2*j]/(fact[j]*fact[j]*power(A(4),j));
            A rem=1;
            for(int i=0;i<=std::min(j,D);++i){
                A coef=i?2*w:w;
                for(int n=0;n<=modes;++n) addmul(g[i].x[n],coef,f[j].x[n]);
                rem=rem-coef;
                w=w*(j-i)/(j+i+1);
            }
            err=err+f[j].err+abs(rem)*f[j].norm;
        }
        for(auto& p:g){p.finish();err=err+p.err;}
        return {std::move(g),upper(err),norm(f,len)+tail+err};
    }
    static V monomial(const Poly& p,const V& angular){
        int D=int(p.coeff.size())-1;
        V curr(D+1),prev(D+1),sum(D+1);
        curr[0]=1;
        for(int j=0;j<=D;++j){
            A z=0;
            for(int n=0;n<=modes;++n)addmul(z,p.coeff[j].x[n],angular[n]);
            V next(D+1);
            for(int i=0;i<=j;++i){
                addmul(sum[i],curr[i],z);
                next[i]=next[i]+(j?2:1)*curr[i]-prev[i];
                if(i<D)next[i+1]=-(j?4:2)*curr[i];
            }
            prev.swap(curr);curr.swap(next);
        }
        return sum;
    }
    A triangle(){
        auto t=tails();
        int D=m==3?90:151,J=N-1;
        auto h=compress(H,N,t[0],D),q=compress(Q,N,t[1],D);
        auto l=compress(L,J,t[2],D),v=compress(VV,J,t[3],D);
        A err=(2*h.err*v.bound+v.err*h.bound)*h.bound+
            abs(c)*(h.err*q.bound*l.bound+q.err*h.bound*l.bound+l.err*h.bound*q.bound);
        // Exact triangle moments in the complement variables u+v+w=1.
        Precision high(1504);
        V fac(3*D+3),inv(3*D+3);
        fac[0]=1;inv[0]=1;
        for(int j=1;j<=3*D+2;++j){fac[j]=fac[j-1]*j;inv[j]=1/fac[j];}
        const int P=3*modes/2+1;
        auto rows=ordered_map(P+1,[&](size_t index){
            V angle(modes+1);
            for(int n=0;n<=modes;++n){
                A y=A(slong(index)*n)/P;
                arb_cos_pi(angle[n].v,y.v,precision);
            }
            auto prepare=[&](const Poly& p){
                V z=monomial(p,angle);
                for(int j=0;j<=D;++j)z[j]=z[j]*fac[j];
                return z;
            };
            V U=prepare(h),B=prepare(q),C=prepare(l),E=prepare(v);
            A y=0;
            for(int j=0;j<=2*D;++j){
                A hh=0,hq=0,vc=0,lc=0;
                for(int i=std::max(0,j-D);i<=std::min(j,D);++i){
                    addmul(hh,U[i],U[j-i]);addmul(hq,U[i],B[j-i]);
                }
                for(int i=0;i<=D;++i){
                    addmul(vc,E[i],inv[j+i+2]);addmul(lc,C[i],inv[j+i+2]);
                }
                y=y+hh*vc+c*hq*lc;
            }
            return (index==0||index==P)?y:2*y;
        });
        A total=0;
        for(auto& y:rows)total=total+y;
        return s*inflate(total/(2*P),err/2);
    }
};
void emit(const char* label,A x,int digits){
    require(x.disjoint_from_zero() && 10*rad(x)*power(A(10),digits)<1,"output width");
    std::cout<<label<<" "<<x.canonical(digits)<<"\n";
}
void run(std::string task){
    Precision bits(432);
    if(task=="real"){
        ordered_map(3,[](size_t i){ground(int(i)-1);return 1;});
        std::cout<<"real R=48 U=rQ in (0,1e-20) at R; left U'+U>1e-63; right U'+U<0\n"
                 <<"uniform real S polynomial radius <1e-51; positive\n";
        emit("Q(0)",initial(0),78);
        emit("S(0)",2*initial(0)/sqrt(A(3)),78);
    }else if(task=="axis"){
        A y=location();
        emit("y*",y,48);
        emit("sqrt8*y*",sqrt(A(8))*y,47);
        emit("sqrt3*y*",sqrt(A(3))*y,47);
    }else if(task=="cubic" || task=="well"){
        Precision p(276);
        int m=task=="cubic"?3:2;
        Inner i(m,m==3?260:748);
        i.lower_half(); i.adjoint();
        A num=i.triangle();
        std::cout<<task<<" m="<<m<<" N="<<i.N<<" H_tail<1e-39 L_tail<1e-36\n";
        emit("numerator",num,31);
        emit("residue",num/(2*i.k),31);
        emit("K=2Res",num/i.k,33);
        emit("half_jump_abs",pi()*abs(num)/(2*i.k),31);
    }else throw std::domain_error("unknown shard");
}
int main(int argc,char** argv){
    try{
        if(argc==1)for(auto s:{"real","axis","cubic","well"})run(s);
        else if(argc==2)run(argv[1]);
        else throw std::domain_error("arguments");
        flint_cleanup_master();
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
