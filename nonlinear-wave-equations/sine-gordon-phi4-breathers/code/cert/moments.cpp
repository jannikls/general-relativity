// Direct moment enclosure for both quartic laws.
// Only the RAII Arb wrappers come from the earlier tree.
#include "arb_core.hpp"
#include <iostream>
using namespace ball;
using B=Arb;
constexpr int L=40,N=1024,P=880;
using Row=std::array<B,L+1>;
B radiusB(const B& x){ B y;arb_get_rad_arb(y.v,x.v);return y; }
bool nz(const B& x){return !arb_is_zero(x.v);}
void am(B& x,const B& u,const B& v){arb_addmul(x.v,u.v,v.v,precision);}

// Index n>=0 stores one complex Fourier coefficient. Its negative mate is equal.
struct Fourier {
    Row f{};
    B loss=0,mass=0;
    void close(){
        B m=0;
        for(int i=0;i<=L;i++){
            int w=i==0?1:2;
            loss=loss+w*radiusB(f[i]);
            f[i]=mid(f[i]);
            m=m+w*abs(f[i]);
        }
        loss=upper(loss); mass=upper(m+loss);
    }
    void add(const Fourier& x,const B& scale){
        loss=loss+abs(scale)*x.loss;
        for(int i=0;i<=L;i++)am(f[i],scale,x.f[i]);
    }
    // Products of two centered polynomials with full Wiener error.
    void product(const Fourier& x,const Fourier& y,const B& scale,const B& negligible){
        B cost=abs(scale)*x.mass*y.mass;
        if(cost<negligible){loss=loss+cost;return;}
        loss=loss+abs(scale)*(x.loss*y.mass+x.mass*y.loss);
        for(int i=0;i<=L;i++)if(nz(x.f[i])){
            B t=scale*x.f[i];
            for(int j=0;j<=L;j++)if(nz(y.f[j])){
                if(i+j>L)loss=loss+2*abs(t*y.f[j]);
                else am(f[i+j],t,y.f[j]);
                if(i && j){
                    am(f[std::abs(i-j)],t,y.f[j]);
                    if(i==j)am(f[0],t,y.f[j]);
                }
            }
        }
    }
};
using Data=std::vector<Fourier>;
using Vec=std::vector<B>;
B norm(const Data& x){B t=0;for(auto& q:x)t=t+q.mass;return upper(t);}
B loss(const Data& x){B t=0;for(auto& q:x)t=t+q.loss;return upper(t);}
void show(const std::string& k,const B& x,int places=45){
    std::cout<<k<<" "<<x.canonical(places)<<std::endl;
}
struct Solve {
    B b,c,a=sqrt(B(3))/2,d=B(3)/4;
    B tiny=B("1e-68");
    Data H=Data(N),Q=Data(N),M=Data(N),G=Data(P),W=Data(P),J=Data(P+2);
    B h,q,eH,eQ,m,mtail,Gbound,Wbound,Cbound;
    Vec fact=Vec(2*N+P+3);
    explicit Solve(bool shifted): b(shifted?B(3)/2:B(1)), c(shifted?-B(1)/2:B(1)/2){
        fact[0]=1;
        for(size_t n=1;n<fact.size();n++)fact[n]=fact[n-1]*int(n);
    }
    B beta(int j,int r)const{return a*fact[j]*fact[r]/fact[j+r+1];}
    B over(const Data& x,const Data& y)const{
        B v=0;
        for(int i=0;i<N;i++)for(int j=N-1-i;j<N;j++)
            v=v+beta(i,j)*x[i].mass*y[j].mass;
        return upper(v);
    }

    // Work in the v^{-j} Laurent basis. The Borel weights enter only afterwards.
    void low(){
        Data f(N+3),g(N+3);Vec threshold(N+3);
        threshold[1]=tiny;
        for(int j=2;j<=N+2;j++)threshold[j]=threshold[j-1]*(j-1)/a;
        auto force=[&](int j){
            Fourier square,r;
            for(int i=1;i<j;i++){
                square.product(f[i],f[j-i],1,threshold[j]);
                r.product(g[i],f[j-i],c,threshold[j]);
            }
            square.close();g[j]=square;r.add(square,b);r.close();
            return r;
        };
        auto regular=[&](int j){
            Fourier rhs=force(j);
            rhs.add(f[j-2],-(j-1)*(j-2));
            rhs.f[1]=0;
            for(int n=0;n<=L;n++)if(n!=1)rhs.f[n]=rhs.f[n]/(1-n*n);
            rhs.close();f[j]=rhs;
        };
        f[1].f[1]=sqrt(2/(5*b*b/6+3*c/4))/2;f[1].close();
        regular(2);
        B q0=b/(5*b*b/6+3*c/4);
        require(abs(f[2].f[0]-q0)+f[2].loss<B("1e-70") &&
                abs(f[2].f[2]+q0/6)+f[2].loss<B("1e-70"),"static/second rows");
        for(int j=3;j<=N-1;j+=2){
            regular(j);
            regular(j+1);
            Fourier rhs=force(j+2);
            f[j].f[1]=inflate(rhs.f[1],rhs.loss/2)/(j*(j+1)-6);
            f[j].close();
            regular(j+1);
        }
        B t=1;
        for(int j=0;j<N;j++){
            H[j].add(f[j+1],t); H[j].close();
            Q[j].add(g[j+1],t); Q[j].close();
            M[j].add(H[j],2*b); M[j].add(Q[j],3*c); M[j].close();
            t=t*a/(j+1);
        }
        B r("1e-54"),h0=norm(H),q0n=norm(Q),v=a/N;
        B dq=over(H,H)+v*r*(2*h0+r);
        B df=b*dq+abs(c)*(over(H,Q)+v*(h0*dq+r*(q0n+dq)));
        B lq=2*v*(h0+r),lf=b*lq+abs(c)*v*(q0n+dq+(h0+r)*lq);
        B self=d*(r+H[N-1].mass+H[N-2].mass)+(1+1/d)*df;
        B lip=d+(1+1/d)*lf;
        h=upper(h0+r);q=upper(q0n+dq);
        eH=upper(loss(H)+r);eQ=upper(loss(Q)+dq);
        mtail=upper(2*b*r+3*abs(c)*dq);m=upper(norm(M)+mtail);
        Gbound=upper(a*h*h);Wbound=upper(a*h*q);
        Cbound=upper(b*Gbound+abs(c)*(Wbound+a*h*Gbound));
        show("H.prefix_plus_tail",h,12);show("Q.prefix_plus_tail",q,12);
        show("M.prefix_plus_tail",m,12);show("H.error",eH,62);show("Q.error",eQ,62);
        show("self.radius_ratio",self/r,12);show("Lipschitz",lip,12);
        require(self<r && lip<1 && eH<B("1e-50") && eQ<B("1e-50"),"low tail");
    }

    // Reflect the entire degree N-1 polynomial, multiply exponential-generating
    // polynomials, then obtain all moments by a reversed Cauchy product.
    void forcing(){
        constexpr int F=2*L+1; // 2F equally spaced angles including both endpoints
        Precision high(2450);
        std::vector<std::array<B,L>> Ghi(P),Whi(P);
        Vec factorial(2*N+1);
        factorial[0]=1;
        for(int i=1;i<=2*N;i++)factorial[i]=factorial[i-1]*i;
        B scale=sqrt(B(3))/2;
        ArbPoly hilbert;
        for(int i=0;i<2*N+P;i++)
            arb_poly_set_coeff_arb(hilbert.v,i,(B(1)/(i+1)).v);
        for(int l=0;l<=F;l++){
            Vec cs(2*L+1);
            for(int i=0;i<=2*L;i++){
                B arg=B(l*i)/F;
                arb_cos_pi(cs[i].v,arg.v,precision);
            }
            auto prepare=[&](const Data& x){
                ArbPoly poly;
                for(int j=0;j<N;j++){
                    B y=x[j].f[0]/2;
                    for(int i=1;i<=L;i++)am(y,x[j].f[i],cs[i]);
                    arb_poly_set_coeff_arb(poly.v,j,(2*y).v);
                }
                arb_poly_taylor_shift(poly.v,poly.v,B(1).v,precision);
                for(int j=0;j<N;j++){
                    B y;arb_poly_get_coeff_arb(y.v,poly.v,j);
                    arb_poly_set_coeff_arb(poly.v,j,(y*factorial[j]*(j%2?-1:1)).v);
                }
                return poly;
            };
            ArbPoly u=prepare(H),v=prepare(Q);
            auto integrate=[&](Data& dest,const ArbPoly& rhs){
                ArbPoly z,reverse,mom;
                arb_poly_mul(z.v,u.v,rhs.v,precision);
                for(int j=0;j<=2*N-2;j++){
                    B y;arb_poly_get_coeff_arb(y.v,z.v,j);
                    arb_poly_set_coeff_arb(reverse.v,2*N-2-j,(scale*y/factorial[j+1]).v);
                }
                arb_poly_mullow(mom.v,reverse.v,hilbert.v,2*N+P,precision);
                Precision acc(320);
                Vec angle(2*L+1);
                for(int n=0;n<=2*L;n++)angle[n]=cs[n]*((l==0||l==F)?1:2)/(2*F);
                for(int p=0;p<P;p++){
                    B y;arb_poly_get_coeff_arb(y.v,mom.v,2*N-1+p);
                    arb_set_round(y.v,y.v,precision);
                    for(int n=0;n<=2*L;n++){
                        if(n<=L)am(dest[p].f[n],angle[n],y);
                        else am((&dest==&G ? Ghi : Whi)[p][n-L-1],angle[n],y);
                    }
                }
            };
            integrate(G,u);integrate(W,v);
        }
        Precision acc(320);
        for(int p=0;p<P;p++){
            G[p].loss=G[p].loss+2*a*h*eH/(p+1);
            W[p].loss=W[p].loss+a*(h*eQ+q*eH)/(p+1);
            for(int i=0;i<L;i++){G[p].loss=G[p].loss+2*abs(Ghi[p][i]);W[p].loss=W[p].loss+2*abs(Whi[p][i]);}
            G[p].close();W[p].close();
        }
        show("G.first_error",G[0].loss,62);show("W.first_error",W[0].loss,62);
    }
    // Descend through moments of the actual continued Borel transform.
    void descend(){
        const B eta=B(4)/5;
        require(a<eta*(sqrt(B(8))-2*a),"off-resonance roots");
        B coeff=4*a*m/(3*P);
        require(coeff<1,"weighted integrability");
        B Jbound=upper((4*Cbound/(3*P))/(1-coeff));
        B Ubound=upper((Cbound+a*m*Jbound)/(P+1));
        show("high_abs_moment",Jbound,12);
        show("high_forcing_moment",Ubound,12);
        B r1=Ubound/(1-eta),r2=r1/(1-eta);
        J[P].loss=Jbound;J[P].close();
        Fourier Gtail;Gtail.loss=Gbound/(P+1);Gtail.close();
        B peak=Jbound;
        for(int p=P-1;p>=0;p--){
            Fourier u;
            u.add(G[p],b);u.add(W[p],c);
            u.loss=u.loss+a*(abs(c)*eH*Gbound+mtail*peak)/(p+1);
            for(int i=0;i<N;i++){
                B w=beta(i,p);
                int r=i+p+1;
                u.product(H[i],r<P?G[r]:Gtail,c*w,tiny);
                u.product(M[i],r<P?J[r]:J[P],w,tiny);
            }
            // J[p+1] is missing only its target. That entry cannot feed the target of u.
            if(p+1<P){
                B y=(d*J[p+2].f[2]-u.f[2])/3;
                B e=upper((d*J[p+2].loss+u.loss)/3+2*radiusB(y));
                Fourier target; target.f[2]=mid(y);target.loss=e;target.close();
                J[p+1].add(target,1);J[p+1].close();
                u.product(M[0],target,a/(p+1),tiny);
                peak=upper(peak+J[p+1].mass);
            }
            Fourier& x=J[p];
            B residual=u.loss;
            for(int n=0;n<=L;n++)if(n!=2){
                B rhs=u.f[n]+3*J[p+1].f[n]-d*J[p+2].f[n];
                x.f[n]=mid(rhs/(4-n*n));
                residual=residual+(n?2:1)*abs(rhs-(4-n*n)*x.f[n]);
            }
            r1=upper(residual+eta*r1);r2=upper(r1+eta*r2);
            x.loss=r2/3;x.close();
            peak=upper(peak+x.mass);
        }
        Fourier end;
        for(int i=0;i<N;i++){
            end.product(H[i],i<P?G[i]:Gtail,a*c,tiny);
            end.product(M[i],i<P?J[i]:J[P],a,tiny);
        }
        end.loss=end.loss+a*(abs(c)*eH*Gbound+mtail*peak);
        B num=inflate(2*end.f[2],upper(end.loss));
        B K=num/(2*a);
        show("moment_budget",peak,12);show("J0.complement_error",J[0].loss,62);
        show("numerator",num,40);show("residue",K/2,40);show("K2",K,40);
        show("abs_half_jump",pi()*K/2,40);
        require(K>0 && radiusB(K)<B("1e-41"),"positive narrow endpoint");
    }
};
int main(int argc,char** argv){
    try{
        Precision bits(320);
        require(argc==2,"job name");
        std::string task=argv[1];
        require(task=="displayed"||task=="shifted","quartic law");
        Solve work(task=="shifted");work.low();work.forcing();work.descend();
        return 0;
    } catch (const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
