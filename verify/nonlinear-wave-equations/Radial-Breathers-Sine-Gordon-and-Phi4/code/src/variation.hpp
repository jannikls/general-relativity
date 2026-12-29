// Low series and cosine algebra.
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
A rad(const A& q){ A e; arb_get_rad_arb(e.v,q.v);return e; }
// Cosine polynomials with an additional error in the full Wiener algebra.
constexpr int modes=38;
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
    if(cost<A("1e-65")){out.err=out.err+cost;return;}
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
    // Low variation and regularized adjoints for a single threshold.
    Series U,X,Y,Hp,Qp,Tp,F,R,B0,T;
    Trig u0,J,j1;
    A ell,p;
    V harmonic;
    static Trig scale(const Trig& u,A z){return combine(u,z,Trig{},0);}
    static void axpy(Trig& x,A z,const Trig& y){ x=combine(x,1,y,z); }
    static void test(A x,A bound,const char* msg){
        if(!(x<bound))throw std::domain_error(std::string(msg)+" "+x.str()+" vs "+bound.str());
    }
    void forward(){
        lower_half();
        const A h=norm(H,N),q=norm(Q,N),r=1+A(1)/N,ss=s*r*r;
        require(power(r,N)<3,"dilation");
        // Dilation r. All finite coefficients are in the original scale.
        A t("1e-55"), betaN=a*r/N,hh=3*h,qq=3*q;
        A dq=9*spill(H,H,N)+betaN*t*(2*hh+t);
        A dt=9*spill(H,Q,N)+betaN*(hh*dq+t*(qq+dq));
        A lip=2*betaN*(hh+t);
        test(ss/d*(t+3*(H[N-1].size()+H[N-2].size()))+(1/d+1/ss)*(b*dq+abs(c)*dt),t,"H tail");
        test(ss/d+(1/d+1/ss)*(b*lip+abs(c)*betaN*(qq+dq+(hh+t)*lip)),1,"H lip");
        test((t+dq+dt)*N/a,A("1e-50"),"derivative tails");
        ell=m==3?A(2)/45:A(26)/9;
        p=-(ell*k+(m==3?A(4):A(12)/5)/(3*k));
        u0=scale(H[0],-A(2)/3);
        J=scale(H[0],2*b/3);
        j1=prod(J,e);
        for(int i=0;i<=modes;++i)if(i!=m)j1.x[i]=j1.x[i]/(m*m-i*i);
        j1.x[m]=0;j1.finish();
        U.resize(N);X.resize(N);Y.resize(N);Hp.resize(N);Qp.resize(N);Tp.resize(N);F.resize(N);
        for(int j=0;j<N-1;++j){
            Hp[j]=scale(H[j+1],(j+1)/a);
            Qp[j]=scale(Q[j+1],(j+1)/a);
            Tp[j]=scale(conv(H,Q,j+1),(j+1)/a);
            F[j]=prod(M[j],u0);
            axpy(F[j],b,Qp[j]);axpy(F[j],2*c,Tp[j]);
            if(j>=3)axpy(F[j],ell*s*a*(A(1)/j+A(1)/(j-1)),H[j-3]);
        }
        auto rhs=[&](int j){return combine(F[j],1,conv(M,U,j),1);};
        auto reg=[&](int j){
            Trig f=rhs(j);
            if(j>=2)axpy(f,-s,U[j-2]);
            f.x[1]=0;
            for(int i=0;i<=modes;++i)if(i!=1) f.x[i]=f.x[i]/(1-i*i);
            f.err=f.err/d;f.finish();U[j]=f;
        };
        reg(0);reg(1);reg(2);
        int n=N-5;
        for(int j=3;j<n;j+=2){
            reg(j);reg(j+1);
            Trig f=rhs(j+2);
            A div=s*(1-A(6)/((j+1)*(j+2)));
            U[j].x[1]=inflate(f.x[1],f.err)/div;U[j].finish();reg(j+1);
        }
        // All tails below are measured at a. 
        A df("1e-48"),dm("1e-49");
        test(2*ell*s*a*(t+H[N-1].size()+H[N-2].size()+H[N-3].size())+
             (2*b+3*abs(c))*(t+dq)*u0.size()+M[N-1].size()*u0.size()+
             (b+2*abs(c))*A("1e-50"),df,"F tail");
        for(int j=n;j<N;++j){df=df+F[j].size();dm=dm+M[j].size();}
        A tu("1e-46"),u=norm(U,n),m0=norm(M,n);
        A rem=spill(M,U,n)+a/n*((m0+dm)*tu+dm*u);
        test(s/d*(tu+U[n-1].size()+U[n-2].size())+(1/d+1/s)*(df+rem),tu,"U tail");
        test(s/d+(1/d+1/s)*(m0+dm)*a/n,1,"U lip");
        A dh=t;
        for(int j=n;j<N;++j)dh=dh+H[j].size();
        A tx=spill(H,U,n)+a/n*((h+t)*tu+dh*u);
        test(tx,A("1e-45"),"X tail");
        for(int j=0;j<n;++j){
            X[j]=conv(H,U,j);
            Y[j]=combine(U[j],2*b,X[j],6*c);
            axpy(Y[j],6*c,prod(u0,H[j]));axpy(Y[j],2*b,Hp[j]);axpy(Y[j],6*c,Qp[j]);
        }
    }
    void adj(Series& out,const Series& src,int n,A source_tail,A v){
        A eta=A(4)/5,minD=m==3?8:3;
        A next=sqrt(A((m+(m==3?2:1))*(m+(m==3?2:1))-1));
        require(a<eta*(next-k) && (next-k-a)*(next+k-a)>A(1)/2 && s>A(1)/2,"inverse");
        A acc=0,buf=0;
        out.resize(N);
        for(int j=0;j<n;++j){
            Trig w=combine(src[j],1,conv(M,out,j),1);
            Trig f=w;
            if(j)axpy(f,2*k*a,out[j-1]);
            if(j>=2)axpy(f,-s,out[j-2]);
            Trig r;
            for(int i=0;i<=modes;++i)if(i!=m)r.x[i]=mid(f.x[i]/(m*m-i*i));
            A err=w.err;
            for(int i=0;i<=modes;++i)if(i!=m){
                A z=w.x[i]-(m*m-i*i)*r.x[i];
                if(j)z=z+2*k*a*out[j-1].x[i];
                if(j>=2)z=z-s*out[j-2].x[i];
                err=err+abs(z);
            }
            acc=upper(err/minD+eta*acc);buf=upper(acc+eta*buf);
            r.err=buf;r.finish();out[j]=r;
            Trig w1=combine(src[j+1],1,conv(M,out,j+1),1);
            A z=inflate(w1.x[m],w1.err);
            if(j)z=z-s*inflate(out[j-1].x[m],out[j-1].err);
            out[j].x[m]=-z/(2*k*a);out[j].finish();
        }
        A dm("1e-49");
        for(int j=n;j<N;++j)dm=dm+M[j].size();
        A dl=source_tail+src[n].size()+spill(M,out,n)+a/n*(dm*norm(out,n)+(norm(M,n)+dm)*v);
        A bd=2*k*a*out[n-1].size()+s*(out[n-2].size()+out[n-1].size());
        test(2*(dl+bd)+(dl+s*out[n-1].size())/(2*k*a-s),v,"adjoint tail");
        test((2+1/(2*k*a-s))*(norm(M,n)+dm)*a/n,1,"adjoint lip");
    }
    void dual(){
        forward();
        Series src(N);
        for(int j=0;j<N;++j)src[j]=prod(M[j],e);
        adj(L,src,N-1,A("2e-49"),A("1e-46"));
        int n=N-5;
        R.resize(N);harmonic.resize(N);
        Series hl(N),P0(N),P1(N);
        for(int j=0;j<n;++j){
            if(j)harmonic[j]=harmonic[j-1]+A(1)/j;
            hl[j]=scale(L[j],harmonic[j]);
            P0[j]=j?scale(L[j-1],a/j):e;
            // Integral of w L(w) dw in powers of z/a, with s=a^2.
            if(j>=2)P1[j]=scale(L[j-2],s/j);
            Trig f=combine(prod(J,L[j]),1,prod(M[j],j1),1);
            axpy(f,1,prod(Y[j],e));axpy(f,1,conv(Y,L,j));
            // ell ((k-z)^2 + (k-z)(k-w)), atom plus L(w)dw.
            axpy(f,2*k*k*ell,P0[j]);axpy(f,-k*ell,P1[j]);
            if(j){axpy(f,-3*k*a*ell,P0[j-1]);axpy(f,a*ell,P1[j-1]);}
            if(j>=2)axpy(f,s*ell,P0[j-2]);
            Trig wh=combine(src[j],1,conv(M,L,j),1);
            axpy(f,-p*harmonic[j],wh);axpy(f,p,conv(M,hl,j));
            if(!j)axpy(f,2*k*p,e);
            if(j==1)axpy(f,-a*p,e);
            R[j]=f;
        }
        require(inflate(R[0].x[m],R[0].err).contains_zero(),"log coefficient");
        A dm("1e-49"),dl("1e-46"),dy("1e-43");
        for(int j=n;j<N;++j){
            dm=dm+M[j].size();dl=dl+L[j].size();
            dy=dy+2*b*Hp[j].size()+6*abs(c)*(Qp[j].size()+u0.size()*H[j].size());
        }
        A ll=norm(L,n),mm=norm(M,n),yy=norm(Y,n);
        A dpoly=dl+L[n-1].size()+L[n-2].size()+L[n-3].size();
        A dr=J.size()*dl+dm*j1.size()+2*dy+spill(Y,L,n)+a/n*(dy*ll+(yy+dy)*dl)
            +ell*100*dpoly;
        // |Harmonic(i+j+1)-Harmonic(j)| times beta <= a for omitted pairs,
        // <= Harmonic(n)*a/n for output degree >= n.
        A dlog=A("1e-46");
        for(int j=n;j<N;++j)dlog=dlog+2*N*M[j].size();
        dr=dr+abs(p)*(dlog+harmonic[n-1]*2*(spill(M,L,n)+a/n*(dm*ll+(mm+dm)*dl)));
        adj(T,R,n-1,dr,A("1e-39"));
    }
    // Polynomials on [0,1] in z/a. Use fast ball polynomial operations.
    static V rev(V f){
        ArbPoly b;
        for(int i=0;i<int(f.size());++i)arb_poly_set_coeff_arb(b.v,i,f[i].v);
        A one=1;arb_poly_taylor_shift(b.v,b.v,one.v,precision);
        for(int i=0;i<int(f.size());++i){
            arb_poly_get_coeff_arb(f[i].v,b.v,i);
            if(i%2)f[i]=-f[i];
        }
        return f;
    }
    static void plus(V& f,A u,const V& g){
        if(f.size()<g.size())f.resize(g.size());
        for(size_t j=0;j<g.size();++j)addmul(f[j],u,g[j]);
    }
    static V mul(const V& f,const V& g){
        ArbPoly b,d;
        for(int i=0;i<int(f.size());++i)arb_poly_set_coeff_arb(b.v,i,f[i].v);
        for(int i=0;i<int(g.size());++i)arb_poly_set_coeff_arb(d.v,i,g[i].v);
        arb_poly_mul(b.v,b.v,d.v,precision);
        V h(f.size()+g.size()-1);
        for(int i=0;i<int(h.size());++i)arb_poly_get_coeff_arb(h[i].v,b.v,i);
        return h;
    }
    static A moment(const V& f,int kind=0){
        A y=0;
        for(int i=kind<0?1:0;i<int(f.size());++i)
            y=y+(kind==0?f[i]/(i+1):kind==1?-f[i]/((i+1)*(i+1)):f[i]/i);
        return y;
    }
    A compute(){
        dual();
        int n=N-5,D=m==3?116:202;
        auto get=[&](Series& f,int len,A tail){
            Poly v=compress(f,len,tail,D);
            test(v.err,A("2e-39"),"compression");test(v.bound,10000,"size");return v;
        };
        auto h=get(H,N,A("1e-55")),q=get(Q,N,A("1e-50")),u=get(U,n,A("1e-46")),
            hp=get(Hp,N-1,A("1e-50")),l=get(L,N-1,A("1e-46")),t=get(T,n-1,A("1e-39"));
        A bh=h.bound,bq=q.bound,bu=u.bound,bd=hp.bound,bl=l.bound,bt=t.bound;
        A eh=h.err,eq=q.err,eu=u.err,ed=hp.err,el=l.err,et=t.err;
        // First variations of norm majorants bound telescoping errors.
        A g=a*bh*bh,eg=2*a*bh*eh,gh=a*bh*bq,egh=a*(bh*eq+eh*bq);
        A gp=(bh+a*bd)*bh,egp=(2*bh+a*bd)*eh+a*ed*bh;
        A ghp=(bh+a*bd)*bq,eghp=(bh+a*bd)*eq+(eh+a*ed)*bq;
        A bc=b*g+abs(c)*(gh+a*bh*g),ec=b*eg+abs(c)*(egh+a*(eh*g+bh*eg));
        A be=2*b*a*bh*bu+3*abs(c)*(a*bq*bu+a*bu*g+2*g)+b*gp
             +2*abs(c)*(ghp+2*g+a*bd*g)+ell*2*k*k*a*bh;
        A ee=2*b*a*(eh*bu+bh*eu)+3*abs(c)*(a*(eq*bu+bq*eu)+a*(eu*g+bu*eg)+2*eg)
             +b*egp+2*abs(c)*(eghp+2*eg+a*(ed*g+bd*eg))+ell*2*k*k*a*eh;
        A edc=b*eg+abs(c)*(egh+a*(2*eg+a*(ed*g+bd*eg)));
        A err=2*ee+4*ec+a*(bl*ee+el*be+bt*ec+et*bc+abs(p)*(bl*ec+el*bc))+2*abs(p)*edc;
        require(u0.size()<2&&H[0].size()<2&&j1.size()<4,"constants");
        // h(0), u0 and j1 use the exact formulas below in the high precision stage.
        Precision high(16*D+768);
        V fac(4*D+12);
        fac[0]=1;for(int i=1;i<int(fac.size());++i)fac[i]=fac[i-1]*i;
        const int P=2*modes+2;
        auto rows=ordered_map(P+1,[&](size_t jj){
            Precision work(16*D+768);
            A k0=sqrt(A(m*m-1)),a0=k0/2,L0=m==3?A(2)/45:A(26)/9;
            A p0=-(L0*k0+(m==3?A(4):A(12)/5)/(3*k0));
            V angle(modes+1);
            for(int i=0;i<=modes;++i){
                A y=A(slong(jj)*i)/P;arb_cos_pi(angle[i].v,y.v,precision);
            }
            A e0=2*angle[m],amp=sqrt(2/(5*b*b/6+3*c/4)),h0=amp*angle[1],u00=-2*h0/3;
            A j10=2*b*amp/3*(angle[m-1]/(2*m-1)-angle[m+1]/(2*m+1));
            V f=monomial(h,angle),w=monomial(q,angle),z=monomial(u,angle),df=monomial(hp,angle);
            V lt=rev(monomial(l,angle)),tt=rev(monomial(t,angle));
            auto convolution=[&](V x,V y){
                for(size_t i=0;i<x.size();++i)x[i]=x[i]*fac[i];
                for(size_t i=0;i<y.size();++i)y[i]=y[i]*fac[i];
                V out=mul(x,y);out.insert(out.begin(),A(0));
                for(size_t i=1;i<out.size();++i)out[i]=a0*out[i]/fac[i];
                return out;
            };
            auto top=[&](const V& x,const V& y){return rev(convolution(rev(x),rev(y)));};
            V G=convolution(f,f),C,E;
            plus(C,b,G);plus(C,c,convolution(f,w));plus(C,c,top(f,G));
            plus(E,2*b,convolution(f,z));plus(E,3*c,convolution(w,z));
            plus(E,3*c,top(z,G));plus(E,3*c*u00+2*c*h0,G);
            plus(E,b,convolution(df,f));plus(E,-b*f[0],f);
            plus(E,2*c,convolution(df,w));plus(E,-2*c*f[0],w);
            plus(E,2*c,top(df,G));
            V hs=rev(f);hs.insert(hs.begin(),A(0));
            A i1=a0*a0*moment(hs);hs.insert(hs.begin(),A(0));
            A i2=a0*a0*a0*moment(hs);
            plus(E,L0,V{i2+k0*i1,-a0*i1});
            A y=e0*E[0]+j10*C[0]+a0*(moment(mul(lt,E))+moment(mul(tt,C))+p0*moment(mul(lt,C),1))
              +p0*e0*moment(C,-1);
            return jj==0||jj==P?y:2*y;
        });
        A total=0;for(auto& x:rows)total=total+x;
        return inflate(total/(2*P),err);
    }
};
