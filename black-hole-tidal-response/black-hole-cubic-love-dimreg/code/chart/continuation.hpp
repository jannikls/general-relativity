#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_q.h>
// Independent of the mass convolution: interpret the same geometric graph
// in the rational function field in z over Q, at exactly h=0.
struct Rat {
    fmpz_poly_q_t r;
    Rat(int a=0){fmpz_poly_q_init(r);if(a)fmpz_poly_q_set_si(r,a);}
    Rat(const Q& q,int n=0):Rat(){
        Q c=q.coeff(0);
        if(c.zero())return;
        fmpz_poly_set_coeff_fmpz(r->num,n,c.a->coeffs);
        fmpz_poly_set_coeff_fmpz(r->den,0,c.a->den);
    }
    Rat(const Rat& a):Rat(){fmpz_poly_q_set(r,a.r);}
    Rat& operator=(const Rat& a){fmpz_poly_q_set(r,a.r);return *this;}
    Rat& operator+=(const Rat& a){fmpz_poly_q_add(r,r,a.r);return *this;}
    bool zero()const{return fmpz_poly_q_is_zero(r);}
    Rat inv()const{Rat v;assert(!zero());fmpz_poly_q_inv(v.r,r);return v;}
    friend Rat operator+(Rat a,const Rat& b){a+=b;return a;}
    friend Rat operator-(const Rat& a,const Rat& b){Rat v;fmpz_poly_q_sub(v.r,a.r,b.r);return v;}
    friend Rat operator*(const Rat& a,const Rat& b){Rat v;if(!a.zero()&&!b.zero())fmpz_poly_q_mul(v.r,a.r,b.r);return v;}
    ~Rat(){fmpz_poly_q_clear(r);}
};
struct Exact{
    Geometry g;
    vector<array<Rat,9>> x;
    Rat z,K,mag;
    Exact(int t):g(1,t),x(g.op.size()),z(Q(1),1),K(1-z*z),mag((1-z)*(1-z)*(1+z).inv()*(1+z).inv()){
        for(size_t i=0;i<g.op.size();i++)if(g.op[i].op=='x')x[i][0]=Rat(g.data[i][0]);
        J n=g.f[N0],k0=g.f[K0],u=g.f[Pot];
        x[n.v.id][0]=1;x[k0.v.id][0]=K;
        x[k0.d[0].id][0]=2*z*z;x[k0.dd[0][0].id][0]=0-4*z*z;
        x[u.d[0].id][0]=z*K.inv();x[u.dd[0][0].id][0]=0-z*(1+z*z)*K.inv()*K.inv();
        x[g.exp0.id][0]=mag;
    }
    void input(int t,int m,const Mode& a){
        for(int n=0;n<int(a.rows.size());n++)
            for(size_t i=0;i<a.basis.size();i++){
                auto [f,l,r]=a.basis[i];auto& u=g.f[f];
                const Q& c=a.rows[n][i];
                assert(c.v>=0);
                if(c.v>0)continue;
                Q v=c.coeff(0)*power(t,l+r),y[]={a.w+(f>=V)-n,Q(l)/t,Q(r)/t};
                x[u.v.id][m]+=Rat(v,n);
                FOR(j){
                    x[u.d[j].id][m]+=Rat(v*y[j],n);
                    for(int o=0;o<=j;o++)x[u.dd[j][o].id][m]+=Rat(v*y[j]*(y[o]-(j==o&&j?Q(1)/t:Q(0))),n);
                }
            }
    }
    void run(){
        for(size_t i=0;i<g.op.size();i++){
            auto [c,l,r]=g.op[i];if(c=='x')continue;
            for(int m=0;m<=8;m++){
                if(c=='+')x[i][m]=x[l][m]+x[r][m];
                if(c=='-')x[i][m]=x[l][m]-x[r][m];
                if(c=='*')for(int j=m;;j=(j-1)&m){
                    x[i][m]+=x[l][j]*x[r][m-j];if(!j)break;
                }
                if(c=='/'){
                    if(!m){x[i][m]=x[l][m].inv();continue;}
                    Rat y;for(int j=m;j;j=(j-1)&m)y+=x[l][j]*x[i][m-j];
                    x[i][m]=0-y*x[i][0];
                }
            }
        }
        for(int i=0;i<11;i++)if(i!=6)for(int m=0;m<=8;m++)if(m!=7)
            assert(x[g.out[i]][m].zero());
    }
    Rat scalar(int y,bool odd){
        auto e=[&](int i){return x[g.out[i]][7];};
        auto f=[&](int i){return x[g.f[i].v.id][8];};
        if(odd)return 0-mag*(K*e(8)*f(V)+((2-y)*e(10)-y*e(9))*f(B)+((2-y)*e(9)-y*e(10))*f(D));
        Rat rr=K*e(0),aa=2*(2-y)*e(4)-y*(e(3)+e(5));
        return 4*K*f(U)*e(7)+(aa-rr)*f(A)+rr*f(C);
    }
};
int continuation(map<int,Mode>& fields,int W,const Vec& sub){
    for(auto& [mask,a]:fields)a.rows.resize(sub.size());
    Rat answer;
    int pts=2*W+6;
    for(int t=2;t<pts+2;t++){
        Exact g(t);for(auto& [m,a]:fields)g.input(t,m,a);
        g.run();
        Vec q={1};
        for(int u=2;u<pts+2;u++)if(u!=t){
            Vec next(q.size()+1);
            for(size_t j=0;j<q.size();j++){
                Q v=q[j]/(t*t-u*u);
                next[j]+= -u*u*v;next[j+1]+=v;
            }
            q=std::move(next);
        }
        Q weight;for(int j=0;j<pts;j++)weight+=q[j]*moment(j).coeff(0);
        answer+=Rat(weight)*g.scalar(t*t,fields.at(8).odd);
    }
    Rat want;for(size_t n=0;n<sub.size();n++)want+=Rat(sub[n],n);
    assert((answer-want).zero()&&fmpz_poly_degree(answer.r->den)==0);
    return fmpz_poly_degree(answer.r->num);
}
