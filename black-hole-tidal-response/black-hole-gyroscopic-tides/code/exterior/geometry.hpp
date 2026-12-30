#include "series.hpp"
// Straight-line program for pointwise residuals. Use reverse differentiation
// for the flat indicial matrix. For the nonlinear source, run forward by
// subsets of legs and *then* by mass degree. Each row is finalized once.
struct Op{char op;int l,r;};
struct Tape{
    vector<Op> op;
    Mat data;
    int len;
    int add(char c,int l,int r,Q x=0){
        op.push_back({c,l,r});data.emplace_back(len);data.back()[0]=x;
        return op.size()-1;
    }
    void evaluate(int m,int n,int stride){
        int p=m*stride+n;
        for(int i=0;i<int(op.size());i++){
            auto [c,l,r]=op[i];if(c=='x')continue;
            Vec& z=data[i];Vec& a=data[l];Vec& b=c=='/'?z:data[r];
            if(c=='+'){z[p]=a[p]+b[p];continue;}
            if(c=='-'){z[p]=a[p]-b[p];continue;}
            if(!p&&c=='/'){z[0]=a[0].inv();continue;}
            Q u;
            for(int j=m;;j=(j-1)&m){
                int y=stride*j, w=p-y;
                for(int d=(c=='/'&&!j);d<=n;d++){
                    auto& x=a[y+d];auto& v=b[w-d];
                    if(x.v!=inf&&v.v!=inf)u+=x*v;
                }
                if(!j)break;
            }
            z[p]=c=='/'?-u*z[0]:std::move(u);
        }
    }
    Vec diff(int f){
        Vec d(op.size());d[f]=1;
        for(int i=f;i>=0;i--){
            if(d[i].zero())continue;
            auto [c,l,r]=op[i];
            if(c=='x')continue;
            if(c=='/'){d[l]+= -d[i]*data[i][0]*data[i][0];continue;}
            if(c=='*'){d[l]+=d[i]*data[r][0];d[r]+=d[i]*data[l][0];continue;}
            d[l]+=d[i];d[r]+=c=='+'?d[i]:-d[i];
        }
        return d;
    }
};
static Tape* recording;
struct X{
    int id=-1;
    X()=default;
    X(const Q& q):id(recording->add('x',0,0,q)){}
    X(int n):X(Q(n)){}
    X(char c,X a,X b):id(recording->add(c,a.id,b.id)){}
    friend X operator+(X a,X b){return X('+',a,b);}
    friend X operator-(X a,X b){return X('-',a,b);}
    friend X operator*(X a,X b){return X('*',a,b);}
    X inv()const{return X('/',*this,*this);}
};
#define FOR(i) for(int i=0;i<3;i++)
struct J{
    X v,d[3],dd[3][3];
    J()=default;
    explicit J(X x):v(x){X z=0;FOR(i){d[i]=z;FOR(j)dd[i][j]=z;}}
    static J input(){J a;a.v=0;FOR(i){a.d[i]=0;for(int j=0;j<=i;j++)a.dd[i][j]=a.dd[j][i]=0;}return a;}
    friend J operator+(J a,const J& b){
        a.v=a.v+b.v;FOR(i){a.d[i]=a.d[i]+b.d[i];for(int j=0;j<=i;j++)a.dd[i][j]=a.dd[j][i]=a.dd[i][j]+b.dd[i][j];}return a;
    }
    friend J operator*(const J& a,const J& b){
        J p;p.v=a.v*b.v;FOR(i){
            p.d[i]=a.d[i]*b.v+a.v*b.d[i];
            for(int j=0;j<=i;j++)p.dd[i][j]=p.dd[j][i]=a.dd[i][j]*b.v+a.v*b.dd[i][j]+a.d[i]*b.d[j]+a.d[j]*b.d[i];
        }return p;
    }
    J chain(X value,X g,X gg)const{
        J u;u.v=value;FOR(i){
            u.d[i]=d[i]*g;for(int j=0;j<=i;j++)u.dd[i][j]=u.dd[j][i]=dd[i][j]*g+d[i]*d[j]*gg;
        }return u;
    }
};
X exponential(X a){return 1+a*(1+a*(X(Q(1)/2)+a*(X(Q(1)/6)+a*X(Q(1)/24))));}
enum {U,A,C,L,R,LL,LR,RR,T,V,B,D,K0,N0,Pot,Count};
struct Geometry:Tape{
    J f[Count];X exp0;vector<int> out;
    Geometry(int size,int t){
        recording=this;len=size;
        for(auto& u:f)u=J::input();
        exp0=0;
        const X half=Q(1)/2;
        J one(X(1)),z(X(0));J x{X(t)},y{X(t)};
        x.d[1]=y.d[2]=1;
        J sg=one+J(X(-1))*x*y;X b=sg.v.inv();
        J pole=sg.chain(b,0-b*b,2*b*b*b)*J(X(Q(1)/4));
        X ec=exponential(f[C].v),ea=exponential(2*f[A].v);
        J ang=f[K0]*f[C].chain(ec,ec,ec);
        J transverse=ang*(one+f[T]);
        J g[3][3];
        g[0][0]=f[N0]*f[A].chain(ea,2*ea,4*ea);
        g[0][1]=g[1][0]=f[L];g[0][2]=g[2][0]=f[R];
        g[1][1]=ang*f[LL]+transverse*pole*y*y;
        g[2][2]=ang*f[RR]+transverse*pole*x*x;
        g[1][2]=g[2][1]=ang*J(half)*(one+f[LR])+transverse*pole*x*y;
        J scale(X(1));scale.d[0]=2;scale.dd[0][0]=4;
        FOR(i)for(int j=0;j<=i;j++)g[i][j]=g[j][i]=scale*g[i][j];
        J area=scale*transverse*sg;
        X ia=area.v.inv(),warp[3];
        FOR(i)warp[i]=half*ia*area.d[i];
        // Symmetric LDL elimination for g inverse.
        X inv[3][3],a0=g[0][0].v.inv(),p=g[0][1].v*a0,q=g[0][2].v*a0;
        X r=g[1][1].v-p*g[0][1].v,u=g[2][2].v-q*g[0][2].v,w=g[1][2].v-p*g[0][2].v;
        X delta=(r*u-w*w).inv();
        inv[1][1]=u*delta;inv[2][2]=r*delta;inv[1][2]=inv[2][1]=0-w*delta;
        FOR(i)if(i)inv[0][i]=inv[i][0]=0-p*inv[1][i]-q*inv[2][i];
        inv[0][0]=a0-p*inv[0][1]-q*inv[0][2];
        X low[3][3][3],gam[3][3][3],F[3][3],raised[3][3];
        FOR(i)FOR(j)FOR(l)low[i][j][l]=half*(g[i][j].d[l]+g[i][l].d[j]-g[j][l].d[i]);
        FOR(i)FOR(j){
            F[i][j]=f[V+j].d[i]-f[V+i].d[j];
            FOR(l){
                X a=0;FOR(o)a=a+inv[i][o]*low[o][j][l];gam[i][j][l]=a;
            }
        }
        X ff=0,stress[3][3];
        FOR(i)FOR(j){X a=0;FOR(l)a=a+inv[i][l]*F[l][j];raised[i][j]=a;}
        FOR(i)FOR(j){X a=0;FOR(l)a=a+F[l][i]*raised[l][j];stress[i][j]=a;ff=ff+inv[i][j]*a;}
        X coupling=exp0*exponential(X(2*k)*f[U].v);
        J phi=f[Pot]+f[U];
        X ddP=0,fibre=X(h-1)*ia;
        FOR(i)for(int j=i;j<3;j++){
            X cov=phi.dd[i][j],psi=half*ia*area.dd[i][j]-2*warp[i]*warp[j];
            FOR(l){cov=cov-gam[l][i][j]*phi.d[l];psi=psi-gam[l][i][j]*warp[l];}
            X vol=X(i==j?1:2)*inv[i][j];
            ddP=ddP+vol*(cov+X(h)*half*(warp[i]*phi.d[j]+warp[j]*phi.d[i]));
            fibre=fibre-vol*(psi+X(h)*warp[i]*warp[j]);
            X ric=0;
            FOR(l)FOR(o)if(l!=i&&o!=j){
                X z0=half*(g[i][o].dd[l][j]+g[j][l].dd[i][o]-g[i][j].dd[l][o]-g[l][o].dd[i][j]);
                FOR(e)z0=z0+low[e][i][o]*gam[e][l][j]-low[e][i][j]*gam[e][l][o];
                ric=ric+inv[l][o]*z0;
            }
            out.push_back((ric-X(h)*(psi+warp[i]*warp[j])-X(k)*phi.d[i]*phi.d[j]+half*coupling*(stress[i][j]-g[i][j].v*ff*X(1/(2*s)))).id);
        }
        out.push_back((fibre-coupling*ff*X(1/(4*s))).id);
        out.push_back((ddP+coupling*ff*X(Q(1)/4)).id);
        // Divergence of F^i_j, using d_i g^{-1} = -g^{-1} (d_i g) g^{-1}.
        FOR(j){
            X v=0;
            FOR(i){
                X dl=X(h)*warp[i]+X(2*k)*phi.d[i];
                FOR(l)dl=dl+gam[l][l][i];
                v=v+dl*raised[i][j];
                FOR(l){
                    X dF=f[V+j].dd[i][l]-f[V+l].dd[i][j];
                    FOR(o)dF=dF-g[l][o].d[i]*raised[o][j];
                    v=v+inv[i][l]*dF-gam[l][i][j]*raised[i][l];
                }
            }
            out.push_back(v.id);
        }
        recording=nullptr;
    }
    void put(const J& a,int pos,const Q& c,Q j,int l=0,int r=0,Q t=1){
        data[a.v.id][pos]+=c;
        Q d[]={j,Q(l)/t,Q(r)/t};
        FOR(i){
            data[a.d[i].id][pos]+=c*d[i];
            for(int b=0;b<=i;b++)data[a.dd[i][b].id][pos]+=c*d[i]*(i==b&&i?d[b]-1/t:d[b]);
        }
    }
    void bg(int stride){
        Q a=1,b=1;Vec e(stride);e[0]=1;
        for(int n=0;n<stride;n++){
            if(n%2)put(f[Pot],n,Q(-1)/n,-n*s);
            else{
                if(n){a=a*(n-2-2/s)/n;b=b*(n-2+2*h/s)/n;}
                put(f[K0],n,a,-n*s);put(f[N0],n,b,-n*s);
            }
            if(n)for(int d=1;d<=n;d+=2)e[n]+= -2*k*e[n-d]/n;
            data[exp0.id][n]=e[n];
            evaluate(0,n,stride);
            for(auto idx:out)assert(data[idx][n].v>=cap-1);
        }
    }
};
