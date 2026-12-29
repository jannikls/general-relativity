// Fixed-horizon verifier. Ratios compare equal L norm.
// Unit du normalization, orthonormal Jacobi basis with positive leading term.
// Search is remote only. The default executable checks a fixed witness stream.
#include <grproof/arb_core.hpp>
#include <iostream>
#include <sstream>
#include <map>
using namespace grproof;
using R=Arb; using Z=Acb; using V=std::vector<R>;
using std::string;
constexpr int N=88;
R sq(R x){return x*x;}
R power10(int n){R r;arb_pow_ui(r.v,R(10).v,n,precision);return r;}
string decimal(R x,int d=50){
    R scale=power10(d), y=x*scale, k;
    Integer n; arf_get_fmpz(n.v,arb_midref(y.v),ARF_RND_NEAR);
    arb_set_fmpz(k.v,n.v);
    require(abs(y-k)<R(1)/2,"ambiguous final digit");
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
#ifdef SEARCH
    string search(int l)const{
        if(!m)return std::to_string(l*(l+1));
        R lo=-16,hi=64;
        for(int k=0;k<290;k++){
            R x=(lo+hi)/2;
            if(count(x,false)>l-b)hi=x;
            else lo=x;
        }
        return decimal((lo+hi)/2,80);
    }
#endif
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
        require(y[l]>R("0.01")&&err<R("1e-132"),"eigenvector residual");
        return y;
    }
    R verify(int l,R x)const{
        require(x>-16&&x<50,"range");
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
V derivative(const V& p,int m,int b){
    V q(p.size()+2);
    for(int j=0;j<int(p.size());j++){
        if(j)q[j-1]=q[j-1]-j*p[j];
        q[j]=q[j]-(R(m)/2+std::clamp(m,-2,2))*p[j];
        q[j+1]=q[j+1]+(j+b+2)*p[j];
        q[j+2]=q[j+2]-R(m)/2*p[j];
    }
    return q;
}
V multiply(const V& p,const V& q){
    V r(p.size()+q.size()-1);
    for(size_t i=0;i<p.size();i++)for(size_t j=0;j<q.size();j++)r[i+j]=r[i+j]+p[i]*q[j];
    return r;
}
// Exact beta moments of u^j (1-u^2)^k.
Z moment(const V& p,int k,const std::vector<Z>& weight){
    V beta(p.size()+weight.size());
    beta[0]=2;
    for(int i=1;i<=k;i++)beta[0]=beta[0]*(2*i)/(2*i+1);
    for(size_t i=2;i<beta.size();i+=2)beta[i]=beta[i-2]*R(i-1)/R(i+2*k+1);
    Z out;
    for(size_t j=0;j<weight.size();j++){
        R z=0;
        for(size_t i=j%2;i<p.size();i+=2)z=z+p[i]*beta[i+j];
        out=out+weight[j]*Z(z);
    }
    return out;
}
std::vector<Z> weight(int n,int a,int b){
    std::vector<Z> w{Z(a),Z(0,b)};
    for(int j=0;j<n;j++){
        w.emplace_back();
        for(int i=j+2;i>0;i--)w[i]=w[i]-Z(0,1)*w[i-1];
    }
    return w;
}
Z coupling(const V& x,const V& y,int m,int b){
    Z val=moment(multiply(derivative(x,m,b),derivative(y,-m,b)),b,weight(5,1,1))
         +moment(multiply(x,y),b+2,weight(3,3,5));
    return inflate(val*Z(5*sqrt(R(15))/32),R("1e-58"));
}
void modes(int l,int m,R E){
    R d=R(7*m*m-1)/4-E;
    require(d.disjoint_from_zero(),"transition");
    Z h=d>0?Z(R(1)/2,sqrt(d)):Z(R(1)/2+sqrt(-d));
    for(int a:{1,-1}){
        if(!m&&a<0)continue;
        int j=a*m;
        Z plus=1,minus=1;
        for(int k=-2;k<=1;k++){
            plus=plus*(h+Z(k,j));minus=minus*(h+Z(k,-j));
        }
        Z C=plus*minus;
        require(C.im().contains_zero()&&C.re()>36*m*m,"TS positivity");
        R ang=sqrt(C.re()-36*m*m);
        for(int s:{-2,2}){
            Z ratio=(s==2?plus:minus)/Z(sqrt(C.re()));
            std::cout<<"W "<<l<<" "<<j<<" "<<s<<" "<<decimal(E-s*(s+1))<<" "<<decimal(d)<<" "
                     <<pairstr(h)<<" "<<decimal(-s-h.re())<<" "<<decimal(ang)<<" "
                     <<decimal(sqrt(C.re()))<<" "<<pairstr(ratio)<<"\n";
        }
    }
}
#ifndef SEARCH
void replay(){
    std::map<int,R> axis;
    for(int m=0;m<=6;m++){
        Spectrum H(m);std::map<int,V> pol;
        for(int l=H.b;l<=6;l++){
            int i=-1,j=-1;string number;
            require(bool(std::cin>>i>>j>>number)&&i==m&&j==l,"witness ordering");
            R x(number);
            modes(l,m,H.verify(l,x));
            pol[l]=H.poly(H.vector_at(mid(x),l));
        }
        for(auto& [l,x]:pol)for(auto& [k,y]:pol){
            Z value=coupling(x,reverse_mode(y,k,H.b),m,H.b);
            require(abs(value)>R("1e-20"),"vanishing projection");
            if(l==k){
                // Conjugate reflection implies exact reality.
                require(value.im().contains_zero() && value.re().disjoint_from_zero(),"real sign");
                if(!m)axis[l]=abs(value);
                std::cout<<"D "<<l<<" "<<m<<" "<<decimal(value.re())<<" "
                         <<decimal(abs(value)/axis.at(l))<<"\n";
            }
            std::cout<<"B "<<m<<" "<<l<<" "<<k<<" "<<pairstr(value)<<" "<<decimal(abs(value))<<"\n";
        }
    }
    string extra; require(!(std::cin>>extra),"extra witness");
}
#endif
int main(int argc,char** argv){
    try{
        Precision bits(768);
        flint_set_num_threads(1);
#ifdef SEARCH
        require(argc==2,"shard index");int m=std::stoi(argv[1]);
        require(m>=0&&m<=6,"shard"); Spectrum H(m);
        for(int l=H.b;l<=6;l++)std::cout<<m<<" "<<l<<" "<<H.search(l)<<"\n";
#else
        (void)argv;require(argc==1,"replay takes stdin");replay();
#endif
        flint_cleanup_master();
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
