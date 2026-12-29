// Validated angular modes, completed pairings and Hermitian spectra.
#include "arb_core.hpp"
#include <iostream>
#include <sstream>
#include <map>
using namespace grproof;
using R=Arb; using Z=Acb; using V=std::vector<R>;
using std::string;
int N=88;
R sq(R x){return x*x;}
R power10(int n){R r;arb_pow_ui(r.v,R(10).v,n,precision);return r;}
string decimal(R x,int d=54){
    R scale=power10(d), y=x*scale, k;
    Integer n; arf_get_fmpz(n.v,arb_midref(y.v),ARF_RND_NEAR);
    arb_set_fmpz(k.v,n.v);
    if(!(abs(y-k)<R(1)/2))throw std::runtime_error("ambiguous final digit "+x.str(65));
    string s=n.str(),sign="";
    if(s[0]=='-'){sign="-";s.erase(0,1);}
    if(int(s.size())<=d)s.insert(0,d+1-s.size(),'0');
    s.insert(s.size()-d,".");
    return sign+s;
}
string pairstr(Z x){return decimal(x.re())+" "+decimal(x.im());}
struct Spectrum{
    int m,b;
    V diag,one,two,u,w;
    explicit Spectrum(int a):m(a),b(std::max(2,a)),diag(N+3),one(N+3),two(N+3),u(N+5),w(N+5){
        for(long j=b;j<=N+4;j++){
            w[j]=R(2*m)/(j*(j+1));
            u[j]=sqrt(R((j*j-4)*(j*j-m*m))/(j*j*(4*j*j-1)));
        }
        R t=R(m*m)/4;
        for(int j=b;j<=N+2;j++){
            diag[j]=j*(j+1)-2*m*w[j]-t*(sq(w[j])+sq(u[j])+sq(u[j+1]));
            one[j]=u[j+1]*(-2*m-t*(w[j]+w[j+1]));
            two[j]=-t*u[j+1]*u[j+2];
        }
    }
    // Reverse LDL, with infinite Schur complement bracket on the last two rows.
    int count(R x,bool penalize)const{
        R norm=2*m+R(m*m)/4, gap=(N+1)*(N+2)-norm-x;
        require(gap>0,"tail");
        R p=penalize?sq(norm)/gap:R(0),d=diag[N]-x-p,e=diag[N-1]-x-p,f=one[N-1];
        int n=0;
        for(int j=N;j>=b;j--){
            require(d.disjoint_from_zero(),"LDL pivot");
            n+=int(d<0);
            if(j==b)break;
            R z=f/d,old=d;
            d=e-f*z;
            if(j>b+1){
                f=one[j-2]-two[j-2]*z;
                e=diag[j-2]-x-sq(two[j-2])/old;
            }
        }
        return n;
    }
    string search(int l)const{
        if(!m)return std::to_string(l*(l+1));
        R span=2*m+R(m*m)/4+1,lo=l*(l+1)-span,hi=l*(l+1)+span;
        for(int k=0;k<325;k++){
            R x=(lo+hi)/2;
            if(count(x,false)>l-b)hi=x;
            else lo=x;
        }
        return decimal((lo+hi)/2,80);
    }
    // Trial vector from a band solve with coordinate l pinned. Only the
    // residual including both omitted rows is used to certify its accuracy.
    V vector_at(R x,int l)const{
        V d=diag,f=one,g=two,y(N+3);
        for(int i=b;i<=N;i++)d[i]=d[i]-x;
        y[l]=1; d[l]=1;
        for(int i=b;i<=N;i++){
            if(i==l||i+1==l){y[i==l?i+1:i]=-f[i];f[i]=0;}
            if(i==l||i+2==l){y[i==l?i+2:i]=-g[i];g[i]=0;}
        }
        for(int j=b;j<N;j++){
            R a=f[j]/d[j],c=g[j]/d[j];
            y[j+1]=y[j+1]-a*y[j];d[j+1]=d[j+1]-a*f[j];
            f[j+1]=f[j+1]-a*g[j];
            y[j+2]=y[j+2]-c*y[j];d[j+2]=d[j+2]-c*g[j];
        }
        R n=0;
        for(int j=N;j>=b;j--){
            y[j]=mid((y[j]-f[j]*y[j+1]-g[j]*y[j+2])/d[j]);
            n=n+sq(y[j]);
        }
        n=sqrt(n);
        for(int j=b;j<=N;j++)y[j]=y[j]/n;
        R err=0;
        for(int j=b;j<=N+2;j++){
            R r=(diag[j]-x)*y[j]+one[j-1]*y[j-1]+two[j-2]*y[j-2];
            if(j<N)r=r+one[j]*y[j+1]+two[j]*y[j+2];
            err=err+sq(r);
        }
        require(y[l]>R("0.01")&&err<R("1e-150"),"eigenvector residual");
        return y;
    }
    R verify(int l,R x)const{
        require(x>-1200&&x<11000,"range");
        for(auto eps:{R("1e-79"),R(1)/4}){
            require(count(x-eps,true)==l-b && count(x-eps,false)==l-b,"left inertia");
            require(count(x+eps,false)==l-b+1 && count(x+eps,true)==l-b+1,"right inertia");
        }
        if(!m){require((x-l*(l+1)).contains_zero(),"spherical");return l*(l+1);}
        return inflate(x,R("1e-79"));
    }
    // Divide out (1-u)^(|m-2|/2) (1+u)^(|m+2|/2).
    V poly(const V& y)const{
        V prev(N+3),cur(N+3),z(N+3);
        int a=std::abs(m-2),c=m+2;
        R norm=2;
        for(int i=1;i<=a+c;i++)norm=norm*2/(i+1)*(i<=a?i:i-a);
        cur[0]=1/sqrt(norm);
        for(int j=b;j<=N;j++){
            V nxt(N+3);
            for(int i=0;i<=j-b+1;i++){
                z[i]=z[i]+cur[i]*y[j];
                nxt[i]=((i?cur[i-1]:R(0))-w[j]*cur[i]-u[j]*prev[i])/u[j+1];
            }
            prev.swap(cur);cur.swap(nxt);
        }
        return z;
    }
};
V reverse_mode(V p,int l,int b){
    for(int i=0;i<int(p.size());i++)if((i+l-b)%2)p[i]=-p[i];
    return p;
}
using P=std::vector<Z>;
Z I(0,1);
P U{0,1},Q{1,0,-1},z{1,-I},t{1,I};
P operator+(P p,const P&q){
    p.resize(std::max(p.size(),q.size()));
    for(size_t j=0;j<q.size();j++)p[j]=p[j]+q[j];return p;
}
P operator*(const P&p,Z a){P r;for(auto&c:p)r.push_back(c*a);return r;}
P operator*(const P&p,const P&q){
    AcbPoly a,b,c;
    for(size_t i=0;i<p.size();i++)acb_poly_set_coeff_acb(a.v,i,p[i].v);
    for(size_t i=0;i<q.size();i++)acb_poly_set_coeff_acb(b.v,i,q[i].v);
    acb_poly_mul(c.v,a.v,b.v,precision);
    P r(p.size()+q.size()-1);
    for(size_t i=0;i<r.size();i++)acb_poly_get_coeff_acb(r[i].v,c.v,i);return r;
}
P powp(P p,int n){P a{1};while(n-->0)a=a*p;return a;}
P deriv(const P&p,int m){ // weighted Q d/du
    P d(p.size());
    for(size_t j=1;j<p.size();j++)d[j-1]=p[j]*Z(long(j));
    return Q*d+p*P{std::clamp(m,-2,2),-std::max(2,std::abs(m))};
}
P D(const P&p,int m){return deriv(p,m)*Z(-1)+p*P{-R(m)/2,2,-R(m)/2};}
P A(const P&p,int m,int a){return z*D(p,m)+Q*p*Z(0,-a);}
struct Profile {
    P p,g,a,r;R E;
    Profile(V v,R e,int m):p(v.begin(),v.end()),g(D(p,m)),a(A(p,m,3)),E(e){
        // z^2 R_m = z^2 (H_m-E*) (z^3 S)/z^3.
        P q=z*z*p*Z(mid(e)-2-R(3*m*m)/4,3*m)+z*(deriv(p,m)+U*p*Z(-1))*Z(0,6)+Q*p*Z(6);
        r=A(q,m,2); // z^3 D R_m
    }
};
struct Moments {
    P weights;
    std::vector<P> M;
    explicit Moments(int b):weights(powp(Q,b)),M(4,P(2*N+2*b+50)){
        R pi;arb_const_pi(pi.v,precision);
        M[1][0]=Z(pi/2);M[2][0]=1;M[3][0]=Z(R(1)/2);
        for(size_t j=0;j<M[0].size();j++){
            if(!(j%2))M[0][j]=Z(R(2)/long(j+1));
            if(j)for(int a=1;a<=3;a++)M[a][j]=I*(M[a-1][j-1]-M[a][j-1]);
        }
    }
    Z eval(const P&p,int a=0)const{
        P q=weights*p;Z v;
        for(size_t j=0;j<q.size();j++)v=v+q[j]*M.at(a).at(j);
        return v;
    }
    R gram(const Profile&x,const Profile&y,int m)const{
        int c=std::min(m,2);
        P w=powp(Q,std::max(2,m)-c)*powp(P{1,1},2*c)*x.p*y.p;
        Z v;
        for(size_t j=0;j<w.size();j++)v=v+w[j]*(M[1][j]*Z(3)+M[2][j]*Z(3)+M[3][j]*Z(2));
        return inflate(v.re()/8,R("1e-73"));
    }
    std::pair<Z,Z> rates(const Profile&x,const Profile&y,int m,int canon)const{
        Z raw,delta;
        if(!canon){
            raw=eval(t*powp(z,5)*x.g*y.g+Q*Q*powp(z,3)*P{3,Z(0,5)}*x.p*y.p);
            delta=eval(powp(z,4)*(x.g*y.r+y.g*x.r));
        }else{
            raw=eval(t*x.a*y.a+Q*Q*P{3,Z(0,5)}*x.p*y.p,3);
            delta=eval(x.a*y.a,1)*Z(x.E+y.E-4-R(3*m*m)/2);
        }
        R err("1e-62");
        return {inflate(raw*Z(5*sqrt(R(15))/32),err),inflate(delta*Z(sqrt(R(15))/192),err)};
    }
};
void eigen(int m,int tag,AcbMat &h,AcbMat &g){
    int n=h.rows();
    AcbMat b(n,n),right(n,n);
    require(acb_mat_solve(b.v,g.v,h.v,precision),"Gram");
    auto guesses=_acb_vec_init(n),roots=_acb_vec_init(n);
    require(acb_mat_approx_eig_qr(guesses,nullptr,right.v,b.v,nullptr,5000,360),"QR");
    require(acb_mat_eig_simple(roots,nullptr,nullptr,b.v,guesses,right.v,precision),"eigenvalue isolation");
    V v;
    for(int i=0;i<n;i++){
        Z a;acb_set(a.v,roots+i);require(a.im().contains_zero()&&a.re().disjoint_from_zero(),"spectral sign");v.push_back(a.re());
    }
    _acb_vec_clear(guesses,n);_acb_vec_clear(roots,n);
    std::sort(v.begin(),v.end(),[](R a,R b){return a<b;});
    for(int i=0;i<n;i++){
        require(!i||v[i]>v[i-1],"eigen order");
        std::cout<<"L "<<tag<<" "<<m<<" "<<i<<" "<<decimal(v[i])<<"\n";
    }
}
void run(int m,int low,int high,bool extra){
    Spectrum H(m);Moments M(H.b);std::vector<Profile> plus,minus;
    for(int l=low;l<=high;l++){
        string cand;
        if(extra)cand=H.search(l);
        else{int a=-1,b=-1;require(bool(std::cin>>a>>b>>cand)&&a==m&&b==l,"witness");}
        R x(cand),E=H.verify(l,x);
        V p=H.poly(H.vector_at(mid(x),l));
        plus.emplace_back(p,E,m);minus.emplace_back(reverse_mode(p,l,H.b),E,-m);
        R d=R(7*m*m-1)/4-E;
        std::cout<<"W "<<m<<" "<<l<<" "<<decimal(E)<<" "<<decimal(d)<<" "<<decimal(sqrt(abs(d)))<<"\n";
    }
    int n=high-low+1;
    AcbMat g(n,n),id(n,n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        id.set(i,j,Z(i==j?1:0));
        R a=M.gram(plus[i],plus[j],m);
        g.set(i,j,Z(a));
        if(!extra)std::cout<<"G "<<m<<" "<<low+i<<" "<<low+j<<" "<<decimal(a)<<"\n";
    }
    for(int tag:{0,1}){
        AcbMat h(n,n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            auto [b,c]=M.rates(plus[i],minus[j],m,tag);
            Z f=b+c;
            require(abs(f)>R("1e-18"),"compensated zero");
            if(i==j)require(f.im().contains_zero(),"reality");
            h.set(i,j,((low+j-H.b)%2)?-f:f);
            std::cout<<(extra?"A ":"B ")<<tag<<" "<<m<<" "<<low+i<<" "<<low+j<<" "
              <<pairstr(b)<<" "<<pairstr(c)<<" "<<pairstr(f)<<" "<<decimal(abs(f))<<"\n";
        }
        if(!extra){
            eigen(m,tag,h,id);
            if(tag)eigen(m,2,h,g);
        }
    }
}
int main(int argc,char**argv){
    try{
        Precision bits(1536);flint_set_num_threads(1);
        if(argc==1){
            for(int m=0;m<=6;m++)run(m,std::max(2,m),6,false);
            string s;require(!(std::cin>>s),"extra witness");
        }else{
            require(argc==3,"m l");int m=std::stoi(argv[1]),l=std::stoi(argv[2]);
            require(m>=0&&m<=64&&l>=std::max(2,m)&&l<=96,"degree");
            N=std::max(100,l+130);run(m,l,l,true);
        }
        flint_cleanup_master();
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
