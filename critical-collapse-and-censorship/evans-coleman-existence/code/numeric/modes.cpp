// New direct convolution engine. Input Taylor tables are real, in powers 1,s,s^2.
// Use contiguous reversed matrix rows and dot products for both solves and residuals.
#define main gate_count_main
#include "gate.cpp"
#undef main
#include <flint/acb_mat.h>
#include <vector>
#include <memory>
#include <sstream>
static int n,d;
static string mode;
static Real mag(const Z&z){Real a;acb_abs(a.v,z.v,prec);return a;}
static void inc(Real&a,const Real&b){arb_add(a.v,a.v,b.v,prec);}
static Real upper(const Real&a){Real t;arb_get_ubound_arf(arb_midref(t.v),a.v,prec);return t;}
static Z operator*(const Z&a,const Z&b){Z z;acb_mul(z.v,a.v,b.v,prec);return z;}
static Z operator*(long j,const Z&a){Z z;acb_mul_si(z.v,a.v,j,prec);return z;}
static Z operator/(const Z&a,long j){Z z;acb_div_si(z.v,a.v,j,prec);return z;}
static Z operator+(const Z&a,const Z&b){Z z;acb_add(z.v,a.v,b.v,prec);return z;}
static Z single(long v){Z z;acb_set_si(z.v,v);return z;}
using Column=vector<Z>;
using Block=vector<Column>;
struct Buffer{
    acb_ptr a;slong len;
    explicit Buffer(long m):a(_acb_vec_init(m)),len(m){}
    Buffer(const Buffer&)=delete;
    ~Buffer(){_acb_vec_clear(a,len);}
    acb_ptr operator[](int i){return a+i;}
};
struct Matrix{
    acb_mat_t m;
    explicit Matrix(int r){acb_mat_init(m,r,r);}
    ~Matrix(){acb_mat_clear(m);}
    acb_ptr operator()(int i,int j){return acb_mat_entry(m,i,j);}
};
struct Patch{
    int id;string kind;
    vector<Real> v;
    Patch(int i,string k,ifstream&f):id(i),kind(k){
        v.reserve(d*d*3*(n+2));
        for(int j=0;j<d*d*3*(n+2);j++){
            string line;check(bool(getline(f,line)),"missing coefficient");v.emplace_back(line);
        }
    }
    void apply(const Z&s,Block&y,Block&center,Block&left,Block&right,Column&sound)const{
        bool dual=(mode=="dip"||mode=="mono")?id>=12:mode=="quad"&&id>=24;
        bool start=kind!="step";
        Buffer M(d*d*(n+1));
        auto at=[&](int i,int j,int k){return M[(i*(n+1)+n-k)*d+j];};
        Real tails[5][5];
        Z ss=s*s;
        Real ab=mag(s),sq=mag(ss);
        for(int i=0;i<d;i++)for(int j=0;j<d;j++){
            auto z=&v[(i*d+j)*3*(n+2)];
            auto u=z+n+2,w=u+n+2;
            Real h=z[0];arb_addmul(h.v,u[0].v,ab.v,prec);arb_addmul(h.v,w[0].v,sq.v,prec);
            tails[i][j]=upper(h);
            for(int k=0;k<=n;k++){
                auto a=at(i,j,k);
                acb_set_arb(a,z[1+k].v);
                acb_addmul_arb(a,s.v,u[1+k].v,prec);acb_addmul_arb(a,ss.v,w[1+k].v,prec);
            }
        }
        auto get=[&](int i,int j){Z z;acb_set(z.v,at(i,j,0));return z;};
        if(start){
            if(kind=="center"){
                if(mode=="mono")y={{single(1),single(-3),2*s}};
                if(mode=="odd")y={{single(1),single(3)/4}};
                if(mode=="dip")y={{Z(),Z(),(-2*s)/3,-2*s,single(1)}};
                if(mode=="quad"){
                    Z h=2*get(4,0),b=2*get(4,4);
                    y={{single(1),single(2),h/4,h,Z()},{Z(),Z(),b/4,b,single(1)}};
                }
            }else{
                if(id==12||id==27)center=y;
                if(id==17)left=y;
                if(id==27&&mode=="quad")right=center;
                if(mode=="odd")y={{single(1),Z()}};
                else if(dual){
                    y=Block(1,Column(d));
                    for(int i=0;i<d;i++)y[0][i]=get(id==27?3:1,i);
                }else{
                    y=Block(d,Column(d));
                    for(int i=0;i<d;i++){
                        y[i][i]=single(1);
                        if(id==12)sound.push_back(get(1,i));
                    }
                }
            }
        }
        if(dual){
            for(int k=0;k<=n;k++){
                Z tr;
                for(int i=0;i<d;i++)acb_add(tr.v,tr.v,at(i,i,k),prec);
                for(int i=0;i<d;i++){
                    acb_sub(at(i,i,k),tr.v,at(i,i,k),prec);
                    for(int j=0;j<i;j++){
                        acb_swap(at(i,j,k),at(j,i,k));
                        acb_neg(at(i,j,k),at(i,j,k));acb_neg(at(j,i,k),at(j,i,k));
                    }
                }
            }
            Real total;
            for(int i=0;i<d;i++)inc(total,tails[i][i]);
            for(int i=0;i<d;i++){
                inc(tails[i][i],total);
                for(int j=0;j<i;j++)swap(tails[i][j],tails[j][i]);
            }
        }
        Real norm;
        for(int i=0;i<d;i++){
            Real r,v;
            for(int j=0;j<d;j++){
                inc(r,tails[i][j]);
                for(int k=0;k<=n;k++){acb_abs(v.v,at(i,j,k),prec);inc(r,v);}
            }
            arb_max(norm.v,norm.v,upper(r).v,prec);
        }
        Real gap;arb_sub(gap.v,Real(to_string(n+1)).v,norm.v,prec);
        check(arb_is_positive(gap.v),"row norm "+to_string(id));
        int m=int(y.size()),stride=d*(n+1);
        Buffer V(m*stride);
        for(int j=0;j<m;j++)for(int k=0;k<d;k++)acb_set(V[j*stride+k],y[j][k].v);
        Matrix L(d),inv(d);Buffer rhs(d);
        if(start&&!(mode=="quad"&&kind=="sound")){
            for(int j=0;j<m;j++)for(int k=0;k<d;k++){
                Z val;acb_dot(val.v,nullptr,0,at(k,0,0),1,V[j*stride],1,d,prec);
                check(acb_contains_zero(val.v),"bad initial vector");
            }
        }
        for(int k=1;k<=n;k++){
            if(start){
                for(int i=0;i<d;i++)for(int j=0;j<d;j++){
                    acb_neg(L(i,j),at(i,j,0));
                    if(i==j)acb_add_ui(L(i,j),L(i,j),k,prec);
                }
                check(acb_mat_inv(inv.m,L.m,prec),"singular inverse");
            }
            for(int j=0;j<m;j++){
                int off=j*stride;
                for(int i=0;i<d;i++)acb_dot(rhs[i],nullptr,0,at(i,0,k),1,V[off],1,d*k,prec);
                for(int i=0;i<d;i++){
                    auto a=V[off+d*k+i];
                    if(start)acb_dot(a,nullptr,0,inv(i,0),1,rhs[0],1,d,prec);
                    else acb_div_ui(a,rhs[i],k,prec);
                }
            }
        }
        for(int j=0;j<m;j++){
            int off=j*stride; Real tail,ps[5];
            for(int i=0;i<d;i++){
                acb_zero(y[j][i].v);
                for(int k=0;k<=n;k++){
                    auto z=V[off+k*d+i];
                    Real v;acb_abs(v.v,z,prec);inc(ps[i],v);
                    acb_add(y[j][i].v,y[j][i].v,z,prec);
                }
            }
            for(int i=0;i<d;i++){
                Real sum;
                for(int k=0;k<d;k++)arb_addmul(sum.v,tails[i][k].v,ps[k].v,prec);
                for(int k=1;k<=n;k++){
                    Z val;acb_dot(val.v,nullptr,0,at(i,0,n),1,V[off+k*d],1,(n+1-k)*d,prec);
                    inc(sum,mag(val));
                }
                arb_max(tail.v,tail.v,upper(sum).v,prec);
            }
            arb_div(tail.v,tail.v,gap.v,prec);
            for(auto&z:y[j])acb_add_error_arb(z.v,tail.v);
        }
    }
};
static vector<unique_ptr<Patch>> table;
static Z bilinear(const Column&a,const Column&b){
    Z out;for(int j=0;j<d;j++)acb_addmul(out.v,a[j].v,b[j].v,prec);return out;
}
static Z eval(const Z&s){
    Block cols,left,center,right,regular;
    Column sound;
    for(auto&tab:table){
        if(tab->id==12&&tab->kind=="sound")regular=cols;
        tab->apply(s,cols,center,left,right,sound);
    }
    if(mode=="odd")return center[0][0]*cols[0][1]+(-1*center[0][1])*cols[0][0];
    if(mode!="quad")return bilinear(center[0],cols[0]);
    Matrix mat(7);
    for(int j=0;j<7;j++){
        auto &v=(j<2?regular[j]:left[j-2]);
        for(int i=0;i<5;i++)acb_set(mat(i,j),v[i].v);
        if(j>=2){
            acb_set(mat(5,j),sound[j-2].v);
            acb_set(mat(6,j),bilinear(cols[0],right[j-2]).v);
        }
    }
    Z out;acb_mat_det(out.v,mat.m,prec);return out;
}
static Z root(int j,int m){
    Z z;acb_exp_pi_i(z.v,(single(2*j)/m).v,prec);return z;
}
int main(int argc,char**argv){
    check(argc==4,"arguments");flint_set_num_threads(1);
    mode=argv[1];n=stoi(argv[2]);prec=stoi(argv[3]);
    d=mode=="odd"?2:mode=="mono"?3:5;
    ifstream f(mode+".coeff");
    int id;string k,line;
    while(f>>id>>k&&id!=-1){getline(f,line);table.emplace_back(new Patch(id,k,f));}
    check(id==-1&&table.size()>25,"short atlas");
    // Larger node numbers, alternate truncations, shared upper bounds on larger parameter disks.
    string x,y,r,R,h,bound;int m;
    if(mode=="mono"){x="2.810552548827147555808200835860600700151836568628105";y="0";r="1e-18";R="0.001";h="1e-34";bound="5e14";m=6;}
    if(mode=="dip"){x="-2.2469130388";y="1.6358236680";r=h=".0001";R=".12";bound="9e15";m=12;}
    if(mode=="quad"){x="-.3846";y="3.6158";r=h=".03";R="2";bound="5e109";m=66;}
    if(mode=="odd"){x="-1.82724";y="6.189826";r=h=".0003";R=".24";bound="2e36";m=20;}
    Z c(x,y),a(r,"0");Buffer data(m),out(m);
    for(int j=0;j<m;j++){
        Z z=eval(c+a*root(j,m));
        if(!j){cout<<mode<<" sample0 "<<prec<<" ";acb_printn(z.v,20,0);cout<<endl;}
        check(acb_is_finite(z.v),"sample");acb_set(data[j],z.v);
    }
    acb_dft(out.a,data.a,m,prec);
    Real gap=alias(Real(bound),Real(r),Real(R),m);
    Real scale(mode=="mono"?"1e-16":"1");
    for(int j=0;j<m;j++){
        Real u;acb_abs(u.v,out[j],prec);arb_div_ui(u.v,u.v,m,prec);
        arb_mul(u.v,u.v,power(scale,j).v,prec);
        if(j==1)arb_neg(u.v,u.v);
        inc(gap,u);
    }
    arb_neg(gap.v,gap.v);
    cout<<"validation radial "<<mode<<" "<<prec<<" nodes "<<m<<" order "<<n<<" gap ";gap.show();cout<<endl;
    check(arb_is_positive(gap.v),"linear term");
    cout<<"PASS fresh CCW +1 CW -1 "<<mode<<" "<<prec<<endl;
}
