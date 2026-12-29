// Second integral for the well. Use C on the upper interval directly,
// with no triangle integration, no second adjoint and no variation fit.
#include "variation.hpp"
A independent(){
    constexpr int N=1080,D=224,P=80;
    Inner u(2,N);
    u.forward();
    Series src(N);
    for(int j=0;j<N;++j)src[j]=prod(u.M[j],u.e);
    u.adj(u.L,src,N-1,A("2e-49"),A("1e-46"));
    auto h=u.compress(u.H,N,A("1e-55"),D);
    auto q=u.compress(u.Q,N,A("1e-50"),D);
    auto l=u.compress(u.L,N-1,A("1e-46"),D);
    // h,q,l include norm slack for all errors. Each integral costs <= a.
    A a=u.a,g=a*h.bound*h.bound,dg=2*a*h.bound*h.err;
    A C=u.b*g+abs(u.c)*a*h.bound*(q.bound+g);
    A dc=u.b*dg+abs(u.c)*a*(h.err*(q.bound+g)+h.bound*(q.err+dg));
    A er=2*dc+a*(l.bound*dc+l.err*C);
    Inner::test(er,A("1e-34"),"upper convolution error");
    auto eval=[&](size_t jj){
        Precision work(4608);
        A step=sqrt(A(3))/2;
        V angles(modes+1),fac(5*D+16);
        for(int i=0;i<=modes;++i)arb_cos_pi(angles[i].v,(A(slong(jj)*i)/P).v,precision);
        fac[0]=1;for(int i=1;i<int(fac.size());++i)fac[i]=fac[i-1]*i;
        auto cv=[&](V x,V y){
            for(size_t i=0;i<x.size();++i)x[i]=x[i]*fac[i];
            for(size_t i=0;i<y.size();++i)y[i]=y[i]*fac[i];
            V z=Inner::mul(x,y);z.insert(z.begin(),A(0));
            for(size_t i=1;i<z.size();++i)z[i]=step*z[i]/fac[i];
            return z;
        };
        // Input polynomials evaluated at a(1-u), output variable z/a.
        V H=Inner::monomial(h,angles),Q=Inner::monomial(q,angles);
        V L=Inner::rev(Inner::monomial(l,angles)),G=cv(H,H),cp;
        Inner::plus(cp,u.b,G);
        Inner::plus(cp,u.c,cv(H,Q));
        Inner::plus(cp,u.c,Inner::rev(cv(Inner::rev(H),Inner::rev(G))));
        A val=2*angles[2]*cp[0]+step*Inner::moment(Inner::mul(L,cp));
        return (jj==0||jj==P)?val:2*val;
    };
    Precision work(4608);
    A sum=0;
    for(const auto& v:ordered_map(P+1,eval))sum=sum+v;
    return inflate(sum/(2*P),upper(er))/sqrt(A(3));
}
int main(){
    try{
        Precision bits(352);
        A answer=independent();
        require(answer>A("0.005") && rad(answer)<A("1e-34"),"K2");
        std::cout<<"well.direct "<<answer.canonical(32)<<"\n";
        flint_cleanup_master();return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
