// Independent spherical solver in (rho,x,i phi,t), M=1. No external solver headers.
// Direct covariant Riemann tensor and metric density.
#include <flint/fmpq.h>
#include <iostream>
#include <sstream>
#include <vector>
#include <array>
#include <map>
#include <tuple>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <ctime>
using namespace std;
struct Q{
    fmpq_t a;
    Q(long n=0,long d=1){fmpq_init(a);if(n)fmpq_set_si(a,n*(d<0?-1:1),abs(d));}
    Q(string s):Q(){assert(!fmpq_set_str(a,s.c_str(),10));}
    Q(const Q& q):Q(){fmpq_set(a,q.a);}
    Q(Q&& q) noexcept:Q(){fmpq_swap(a,q.a);}
    Q& operator=(Q q){fmpq_swap(a,q.a);return *this;}
    ~Q(){fmpq_clear(a);}
    explicit operator bool()const{return !fmpq_is_zero(a);}
    friend bool operator==(const Q& p,const Q& q){return fmpq_equal(p.a,q.a);}
    Q& operator+=(const Q& q){fmpq_add(a,a,q.a);return *this;}
    Q& operator-=(const Q& q){fmpq_sub(a,a,q.a);return *this;}
    void add(const Q& x,const Q& y){if(x&&y)fmpq_addmul(a,x.a,y.a);}
    friend Q operator+(Q p,const Q& q){return p+=q;}
    friend Q operator-(Q p,const Q& q){return p-=q;}
    friend Q operator*(const Q& p,const Q& q){Q z;if(p&&q)fmpq_mul(z.a,p.a,q.a);return z;}
    friend Q operator/(const Q& p,const Q& q){assert(q);Q z;fmpq_div(z.a,p.a,q.a);return z;}
    friend ostream& operator<<(ostream& o,const Q& q){auto b=fmpq_get_str(nullptr,10,q.a);o<<b;flint_free(b);return o;}
};
Q pw(Q a,int b){if(b<0)return Q(1)/pw(a,-b);Q r=1;while(b--)r=r*a;return r;}
using Vec=vector<Q>;using Mat=vector<Vec>;
int M=1;
#define LOOP(i,n) for(int i=0;i<n;++i)
#define CO(i) LOOP(i,4)
#define SUB(i,m) for(int i=m;i;i=(i-1)&(m))
struct S{
    Q c[16];
    S()=default;
    S(Q v){c[0]=v;}
    S(int i){c[0]=i;}
    void add(const S& x,const S& y){
        for(int i=0;i<=M;i++)if(x.c[i]){
            int free=M^i;
            SUB(j,free)c[i+j].add(x.c[i],y.c[j]);
            c[i].add(x.c[i],y.c[0]);
        }
    }
    S& operator+=(const S& s){for(int i=0;i<=M;i++)c[i]+=s.c[i];return *this;}
    S& operator-=(const S& s){for(int i=0;i<=M;i++)c[i]-=s.c[i];return *this;}
    friend S operator+(S a,const S& b){return a+=b;}
    friend S operator-(S a,const S& b){return a-=b;}
    friend S operator*(const S& a,const S& b){S t;t.add(a,b);return t;}
    S exp()const{assert(!c[0]);S y=1;for(int i=4;i;i--)y=1+S(Q(1,i))*(*this)*y;return y;}
};
struct J{
    S a,d[4],h[4][4];
    J()=default;
    explicit J(Q n,int j=-1,Q b=0,Q c=0){a=n;if(j>=0){d[j]=b;h[j][j]=c;}}
    friend J operator+(J t,const J& r){
        t.a+=r.a;LOOP(i,3){t.d[i]+=r.d[i];LOOP(j,3)t.h[i][j]+=r.h[i][j];}return t;
    }
    friend J operator*(const J& u,const J& v){
        J t;t.a=u.a*v.a;
        LOOP(i,3){
            t.d[i]=u.a*v.d[i]+u.d[i]*v.a;
            for(int j=0;j<=i;j++)t.h[i][j]=t.h[j][i]=u.a*v.h[i][j]+u.h[i][j]*v.a+u.d[i]*v.d[j]+u.d[j]*v.d[i];
        }return t;
    }
    J ex(int b)const{
        J t;t.a=(S(b)*a).exp();
        LOOP(i,3){t.d[i]=b*t.a*d[i];LOOP(j,3)t.h[i][j]=b*t.a*(h[i][j]+b*d[i]*d[j]);}return t;
    }
};
using Data=array<J,8>;
struct Curvature{
    S ric[4][4],C[4][4],D[4][4];
    Curvature(const Data& v,Q r,Q x,bool flux=false){
        Q s=1-x*x,y=r-1,z=r+1;
        J U=J(y/z,0,2/pw(z,2),Q(-4)/pw(z,3))*v[0].ex(2),
          W=J(z/y,0,Q(-2)/pw(y,2),4/pw(y,3))*v[0].ex(-2),
          area=J(y*z,0,2*r,2)*v[2].ex(1);
        J g[4][4];
        g[0][0]=v[1].ex(2);g[0][1]=v[3];g[0][2]=v[4];
        g[1][1]=area*J(1/s,1,2*x/pw(s,2),2/pw(s,2)+8*x*x/pw(s,3));
        g[2][2]=area*J(0-s,1,2*x,2);
        g[3][3]=J(-1)*U;
        LOOP(i,3){
            g[i][3]=g[3][i]=U*v[5+i];
            for(int j=i;j<3;j++)g[i][j]=g[j][i]=W*g[i][j]+g[3][3]*v[5+i]*v[5+j];
        }
        S inv[4][4],lc[4][4][4],gam[4][4][4];
        CO(i){
            Q a=1/g[i][i].a.c[0];inv[i][i].c[0]=a;
        }
        for(int m=1;m<=M;m++)CO(i)for(int j=0;j<=i;j++){
            Q a;CO(l){SUB(b,m)a.add(g[i][l].a.c[b],inv[l][j].c[m-b]);}
            inv[i][j].c[m]=inv[j][i].c[m]=(0-a)*inv[i][i].c[0];
        }
        CO(i)CO(j)for(int l=0;l<=j;l++)
            lc[i][j][l]=lc[i][l][j]=S(Q(1,2))*(g[i][j].d[l]+g[i][l].d[j]-g[j][l].d[i]);
        CO(i)CO(j)for(int l=0;l<=j;l++){
            CO(k)gam[i][j][l].add(inv[i][k],lc[k][j][l]);
            gam[i][l][j]=gam[i][j][l];
        }
        CO(i)for(int j=0;j<=i;j++){
            CO(k)if(k!=i)CO(l)if(l!=j){
                S a=S(Q(1,2))*(g[k][j].h[i][l]+g[i][l].h[k][j]-g[i][j].h[k][l]-g[k][l].h[i][j]);
                CO(b){a.add(lc[b][i][l],gam[b][k][j]);a-=lc[b][k][l]*gam[b][i][j];}
                ric[i][j].add(inv[k][l],a);
            }
            ric[j][i]=ric[i][j];
        }
        if(flux){
            S det;array<int,4> p={0,1,2,3};
            do{
                int sign=1;S b=1;
                CO(i){b=b*g[i][p[i]].a;for(int j=0;j<i;j++)if(p[j]>p[i])sign=-sign;}
                det+=sign*b;
            }while(next_permutation(p.begin(),p.end()));
            S root(z*z);assert(root.c[0]*root.c[0]==det.c[0]);
            for(int m=1;m<=M;m++)root.c[m]=(det.c[m]-(root*root).c[m])/(2*root.c[0]);
            CO(i)CO(j){
                D[i][j]=root*inv[i][j];C[i][j]=gam[0][i][j];
                if(i==0){CO(k)C[i][j]-=gam[k][j][k];}
            }
        }
    }
    Q current(int j,int k)const{
        Q y;
        for(int m=0;m<=M;m++)if((m&j)&&!(m&k)){
            CO(a)CO(b)y+=D[a][b].c[m]*C[a][b].c[M-m]-C[a][b].c[m]*D[a][b].c[M-m];
        }return y;
    }
};
Q fact(int i){return i?i*fact(i-1):Q(1);}
using Jet=array<Q,3>;
struct Harm{
    Jet y,xp,yp;
    Harm(int l,int m,Q x,Q t){
        int a=abs(m);Q s=t*t;
        // Monic derivative of the Legendre polynomial by Rodrigues' formula.
        Q p,q;
        for(int i=0;2*i<=l-a;i++){
            int b=l-a-2*i;
            Q c=Q((i%2?-1:1)*fact(2*l-2*i)/(fact(i)*fact(l-i)*fact(b)))*fact(l)*fact(l-a)/fact(2*l);
            p+=c*pw(x,b);if(b)q+=c*b*pw(x,b-1);
        }
        Q u=pw(t,a)*p,du=pw(t,a)*q-a*x*u/s,lambda=l*(l+1)-m*m/s;
        Q dd=(2*x*du-lambda*u)/s,d3=(4*x*dd+(2-lambda)*du+2*m*m*x*u/(s*s))/s;
        y={u,du,dd};yp={s*du,s*dd-2*x*du,s*d3-4*x*dd-2*du};
        xp={m*u/s,m*(du+2*x*u/s)/s,m*(dd+4*x*du/s+2*u/s+8*x*x*u/(s*s))/s};
    }
};
struct Node{
    Q x,t,s,w;map<pair<int,int>,Harm> table;
    Node(int a,int b):x(b*b-a*a,b*b+a*a),t(2*a*b,b*b+a*a),s(t*t){}
    const Harm& Y(int l,int m){return table.try_emplace({l,m},l,m,x,t).first->second;}
};
vector<Node> angles;
Mat lagrange(const Vec& x){
    Mat c;
    LOOP(i,int(x.size())){
        Vec p={1};
        LOOP(j,int(x.size()))if(j!=i){
            Vec r(p.size()+1);
            LOOP(k,int(p.size())){auto z=p[k]/(x[i]-x[j]);r[k+1]+=z;r[k]-=z*x[j];}p=std::move(r);
        }c.push_back(p);
    }return c;
}
bool high=false;
void init(){
    angles={{1,6},{2,7},{3,8},{4,7},{5,7},{5,9},{6,7},{7,8},{3,10},{2,9},{4,9}};
    if(high)for(int j=12;j<=17;j++) angles.emplace_back(j,23);
    Vec xs;for(auto& n:angles)xs.push_back(n.x*n.x);
    auto c=lagrange(xs);LOOP(i,int(xs.size()))LOOP(j,int(xs.size()))angles[i].w+=c[i][j]/(2*j+1);
}
Q norm(int l,int m){Q q;for(auto& p:angles)q+=p.w*pw(p.Y(l,m).y[0],2);return q;}
enum {P,A,B,L,V,Z};
void field(Data& d,Node& p,int mask,int l,int m,int var,Jet r){
    const auto& y=p.Y(l,m);
    auto add=[&](J& t,const Jet& x){
        t.a.c[mask].add(r[0],x[0]);t.d[0].c[mask].add(r[1],x[0]);
        t.d[1].c[mask].add(r[0],x[1]);t.d[2].c[mask].add(m*r[0],x[0]);
        t.h[0][0].c[mask].add(r[2],x[0]);t.h[1][1].c[mask].add(r[0],x[2]);
        t.h[2][2].c[mask].add(m*m*r[0],x[0]);t.h[0][1].c[mask].add(r[1],x[1]);
        t.h[0][2].c[mask].add(m*r[1],x[0]);t.h[1][2].c[mask].add(m*r[0],x[1]);
        LOOP(i,3)LOOP(j,i)t.h[i][j].c[mask]=t.h[j][i].c[mask];
    };
    if(var==L||var==Z){int b=var==L?3:6;add(d[b],y.xp);add(d[b+1],y.yp);}
    else add(d[var==V?5:var],y.y);
}
Vec project(const Curvature& c,Node& p,int mask,int l,int m,bool odd,bool transverse){
    auto r=[&](int i,int j){return c.ric[i][j].c[mask];};
    auto& h=p.Y(l,m);Q y=h.y[0],b=h.y[1],s=p.s;
    if(transverse){int i=odd?3:0;return {(m*y*r(i,1)+b*r(i,2))/(l*(l+1))};}
    if(odd)return {y*r(3,0)};
    Vec q={y*r(3,3),y*r(0,0),y*(s*r(1,1)-r(2,2)/s)};
    if(l)q.push_back((s*b*r(0,1)+m*y*r(0,2)/s)/(l*(l+1)));
    return q;
}
struct Id{
    string name;int m=0,l=0,w=0;bool odd=false,spin=false;
    Id(string a):name(a){
        istringstream input(a);string b;
        while(getline(input,b,',')){
            m+=stoi(b.substr(2));l+=b[1]-48;w+=b[0]=='J'?-1:b[1]-48;
            odd^=b[0]!='E';spin|=b[0]=='J';
        }
    }
};
Q amp(Id a){
    int l=a.l,m=a.m,b=abs(m);
    if(a.spin)return 2;
    if(!a.odd)return ((l-b)/2)%2?-1:1;
    auto& p=angles[0];(void)p;
    Q v,der;
    for(int i=0;i*2<=l-b;i++){
        int j=l-b-2*i;
        Q c=Q((i%2?-1:1)*fact(2*l-2*i)/(fact(i)*fact(l-i)*fact(j)))*fact(l)*fact(l-b)/fact(2*l);
        v+=c;der+=j*c;
    }
    return m?Q(-1)/(m*v):2/der;
}
Q transfer(Id a){
    int l=a.l;Q d=Q(1L<<l)*fact(l)*fact(l)/fact(2*l);
    return amp(a)*d*(a.odd?Q(2*(l+1)*(l+2),l):Q(-2*(l+1),l-1));
}
Jet powerJet(Q r,int n){
    return {pw(r,n),n*pw(r,n-1),n*(n-1)*pw(r,n-2)};
}
Jet times(Jet x,Jet y){
    return {x[0]*y[0],x[0]*y[1]+x[1]*y[0],x[0]*y[2]+2*x[1]*y[1]+x[2]*y[0]};
}
void add(Jet& a,const Jet& r,Q f){LOOP(i,3)a[i].add(r[i],f);}
using Profile=map<pair<int,int>,Jet>;
Profile incident(Id a,Q r){
    int l=a.l;Profile u;
    if(a.spin){add(u[{1,Z}],powerJet(r-1,-1),2);return u;}
    if(a.odd){
        Q v=transfer(a);
        for(int i=0;i<=l+1;i++){
            add(u[{l,Z}],powerJet(r-1,i),v);
            v=v*(l+i)*(l+1-i)/(2*(i+2)*(i+1));
        }
    }else{
        Q c=amp(a)/(l*(l-1));
        for(int j=l;j>0;j-=2){
            add(u[{l,B}],powerJet(r,j-1),-4*j*c);
            add(u[{l,P}],powerJet(r,j),j*(j-1)*c);
            add(u[{l,P}],powerJet(r,j-2),-j*(j-1)*c);
            c=(0-c)*j*(j-1)/((l-j+2)*(l+j-1));
        }
    }
    return u;
}
struct Lin{
    int n;map<int,Vec> rows;
    explicit Lin(int size):n(size){}
    void push(Vec row){
        assert(int(row.size())==n+1);
        LOOP(i,n)if(row[i]){
            Q q=row[i];
            if(!rows.count(i)){
                for(int j=i;j<=n;j++)row[j]=row[j]/q;
                rows[i]=std::move(row);return;
            }
            auto& a=rows[i];for(int j=i+1;j<=n;j++)row[j]-=q*a[j];
        }
        if(row[n]){cerr<<"inconsistent "<<row[n]<<" rank "<<rows.size()<<"/"<<n<<endl;abort();}
    }
    Vec result(bool perturb){
        Vec z(n);
        for(int i=n-1;i>=0;i--){
            if(!rows.count(i)){if(perturb)z[i]=Q(3*i-7,13);continue;}
            auto& row=rows.at(i);z[i]=row.back();for(int j=i+1;j<n;j++)z[i]-=row[j]*z[j];
        }return z;
    }
};
struct Basis{
    bool edge;
    int n,k=5,den=6;
    Vec grid;Mat interp;
    Basis(bool local):edge(local){
        n=edge?(high?44:38):20;Vec nodes;
        LOOP(i,n){
            Q d((i%2?-1:1)*(i/2+1),26);nodes.push_back(d);grid.push_back(1+d);
        }
        if(edge){
            interp=lagrange(nodes);
            LOOP(i,n)for(auto& x:interp[i])x=x*pw(nodes[i],den)*pw(2+nodes[i],8);
        }
    }
    Jet basis(Q r,int w,int v,int j){
        if(edge)return powerJet(r-1,j);
        int shift=v==Z||v==L;
        return times(powerJet(r,w+4+shift-j),times(powerJet(r-1,-2),powerJet(r+1,-2)));
    }
    map<tuple<int,int,int>,Mat> symbols;
    Mat& symbol(int p,int l,int v){
        auto key=make_tuple(p,l,v);if(symbols.count(key))return symbols.at(key);
        M=1;auto& mtx=symbols[key];
        auto& node=angles[0];int m=(l+(v==Z||v==L))%2;
        auto& h=node.Y(l,m);
        LOOP(j,3){
            Data a;Jet unit={};unit[j]=1;
            field(a,node,1,l,m,v,unit);
            Curvature op(a,grid[p],node.x);
            Vec row=project(op,node,1,l,m,v>=V,v==Z||v==L);
            LOOP(i,int(row.size())){
                Q d=pw(h.y[0],2);
                if(v==L||v==Z||i==3)d=(node.s*pw(h.y[1],2)+m*m*d/node.s)/(l*(l+1));
                row[i]=row[i]/d;
            }
            mtx.push_back(row);
        }
        return mtx;
    }
};
struct Line{int f,i,j;Vec vals;};
map<string,vector<Line>> physical;
map<string,Q> finite;
void parse(){
    ifstream in("reg.out");assert(in);string line;
    while(getline(in,line)){
        istringstream s(line);string tag,id,x;s>>tag>>id;
        if(tag=="coef"){
            Line u;s>>u.f>>u.i>>u.j;while(s>>x)u.vals.emplace_back(x);
            physical[id].push_back(u);
        }
        if(tag=="read"){while(s>>x)finite[id]=Q(x);}
    }
}
Vec pin(Id a,int l,int v){
    Vec u(10);auto n=norm(l,a.m);
    for(auto& line:physical.at(a.name)){
        int b=line.f<=2?line.f:line.f<=4?L:line.f==9?V:Z;
        if(b!=v)continue;
        Q projection;
        for(auto& node:angles){
            auto& y=node.Y(l,a.m);Q factor=y.y[0];
            int sign=line.f==3||line.f==10?1:-1;
            if(v==L||v==Z)factor=(sign*node.t*y.y[1]-a.m*node.x*y.y[0]/node.t)/(l*(l+1));
            projection+=node.w*pw(node.t,line.i+line.j)*factor;
        }
        LOOP(i,10)u[i].add(projection/n,line.vals[i]);
    }
    return u;
}
struct Field{
    Id a;Basis& mesh;
    map<pair<int,int>,pair<int,Vec>> answer;
    Field(Id id,Basis& b):a(id),mesh(b){}
    Profile values(Q r){
        if(a.name.find(',')==string::npos)return incident(a,r);
        Profile y;
        for(auto& [key,v]:answer){
            auto [l,f]=key;
            LOOP(i,int(v.second.size()))if(v.second[i])add(y[key],mesh.basis(r,a.w,f,v.first+i),v.second[i]);
        }
        return y;
    }
    Q coeff(int l,int v,int j){
        if(a.name.find(',')==string::npos){
            // extract incident Laurent polynomial by the radial recurrence
            if(v==Z){
                Q q=0,c=transfer(a);int b=l+1-j;
                for(int i=0;i<=l+1;i++){
                    if(i>=b&&b>=0)q+=c*(fact(i)/(fact(b)*fact(i-b)))*((i-b)%2?-1:1);
                    c=c*(l+i)*(l+1-i)/(2*(i+2)*(i+1));
                }return q;
            }
            Q c=amp(a)/(l*(l-1)),q;
            for(int i=l;i>0;i-=2){
                if(v==B&&l-j==i-1)q+=-4*i*c;
                if(v==P)q+=c*i*(i-1)*((l-j==i)-(l-j==i-2));
                c=(0-c)*i*(i-1)/((l-i+2)*(l+i-1));
            }
            return q;
        }
        auto& y=answer.at({l,v}).second;
        Q q;for(int i=j;i>=0;i-=2)if(i<int(y.size()))q+=y[i]*((j-i)/2+1);return q;
    }
};
using Group=map<int,Field*>;
Data assemble(Group& f,map<int,Profile>& g,Node& node){
    Data d;
    for(auto& [mask,p]:g)for(auto& [key,jet]:p)field(d,node,mask,key.first,f.at(mask)->a.m,key.second,jet);
    return d;
}
map<int,Profile> profiles(Group& f,Q r){
    map<int,Profile> g;for(auto [i,u]:f)g[i]=u->values(r);return g;
}
Q charge(Id e,Id b){
    if(e.odd)swap(e,b);
    int m=e.m+b.m;assert(!e.odd&&b.odd&&abs(m)<=1);
    Q z;for(auto& p:angles){
        auto& k=p.Y(1,-m);auto& h=p.Y(b.l,b.m);
        z+=p.w*p.Y(e.l,e.m).y[0]*(p.s*k.xp[0]*h.xp[0]-k.yp[0]*h.yp[0]/p.s);
    }
    return z*transfer(e)*transfer(b)/(2*norm(1,m));
}
bool pinQ=false; Q pinValue, pole;
#include "enclose.hpp"
struct Run{
    Basis mesh;int seed;
    map<string,Field> memo;
    Run(bool edge,int setting):mesh(edge),seed(setting){}
    Field& solve(const string& label,vector<string> legs,int target=-1){
        string id=label+(target<0?"":"/"+to_string(target));
        if(memo.count(id))return memo.at(id);
        Id a(label);auto& sol=memo.try_emplace(id,a,mesh).first->second;
        if(legs.size()==1)return sol;
        bool edge=mesh.edge;int full=(1<<legs.size())-1;Group g;
        for(int i=1;i<full;i++){
            vector<string> sub;string key;
            LOOP(j,int(legs.size()))if(i&(1<<j)){sub.push_back(legs[j]);key+=(key.empty()?"":",")+legs[j];}
            g[i]=&solve(key,sub);
        }
        int low=target<0?max(abs(a.m),edge?abs(g.at(1)->a.l-g.at(2)->a.l):0):target;
        int high=target<0?a.l:target;
        map<int,vector<int>> vars;
        for(int l=low;l<=high;l++){
            if((l+a.l+int(a.odd))%2){if(a.odd||l>=2)vars[l]={a.odd?Z:L};}
            else if(a.odd){if(l)vars[l]={V};}
            else vars[l]=l>=2?vector<int>{P,A,B}:vector<int>{P,A};
        }
        map<int,Mat> rhs;
        for(auto& [l,v]:vars)rhs[l].resize(mesh.n);
        M=full;
        LOOP(j,mesh.n){
            Q r=mesh.grid[j];auto h=profiles(g,r);
            for(auto& p:angles){
                auto d=assemble(g,h,p);Curvature c(d,r,p.x);
                for(auto& [l,var]:vars){
                    auto v=project(c,p,full,l,a.m,a.odd,var[0]==Z||var[0]==L);
                    auto& row=rhs[l][j];row.resize(v.size());
                    LOOP(i,int(v.size()))row[i]-=p.w*v[i];
                }
            }
        }
        for(auto& [l,var]:vars){
            int start=edge&&a.spin&&a.odd?-1:0;
            int width=edge?mesh.k+1-start:a.w+9;
            int cols=width*var.size(),neq=rhs[l][0].size();
            Lin sys(cols);Q nrm=norm(l,a.m);
            vector<Mat> coeff(edge?mesh.den+mesh.k-1:mesh.n,Mat(neq,Vec(cols+1)));
            LOOP(j,mesh.n){
                Mat rows(neq,Vec(cols+1));
                LOOP(i,neq)rows[i].back()=rhs[l][j][i]/nrm;
                LOOP(b,int(var.size())){
                    int v=var[b];auto& u=mesh.symbol(j,l,v);
                    LOOP(d,width){
                        Jet y=mesh.basis(mesh.grid[j],a.w,v,start+width-1-d);
                        LOOP(i,neq)LOOP(w,3)rows[i][d*var.size()+b].add(u[w][i],y[w]);
                    }
                }
                if(edge){
                    LOOP(h,int(coeff.size()))LOOP(i,neq)LOOP(b,cols+1)coeff[h][i][b].add(rows[i][b],mesh.interp[j][h]);
                }else coeff[j]=std::move(rows);
            }
            for(auto& mat:coeff)for(auto& row:mat)sys.push(row);
            if(edge&&seed!=2&&!a.spin&&l==1&&var[0]==Z){
                Vec c(cols+1);c[cols-1]=1;c.back()=pinQ?pinValue:charge(g[1]->a,g[2]->a);sys.push(c);
                cout<<"J "<<label<<" "<<c.back()<<endl;
            }
            if(pinQ && label=="J10,E20" && l==1 && var[0]==Z){
                Vec c(cols+1);c[cols-1]=1;c.back()=pole;sys.push(c);
            }
            if(!edge){
                LOOP(b,int(var.size())){
                    Vec ref;if(target<0)ref=pin(a,l,var[b]);
                    LOOP(d,min(10,width)){
                        if(target>=0&&(b||d!=a.w-l||int(sys.rows.size())==cols))continue;
                        Vec c(cols+1);for(int i=d;i>=0;i-=2)c[(width-1-i)*var.size()+b]=(d-i)/2+1;
                        if(target<0)c.back()=ref[d];
                        sys.push(c);
                    }
                }
                assert(int(sys.rows.size())==cols);
            }
            auto x=sys.result(seed==1);
            LOOP(b,int(var.size())){
                Vec v(width);LOOP(i,width)v[width-1-i]=x[i*var.size()+b];
                sol.answer[{l,var[b]}]={start,v};
            }
        }
        return sol;
    }
    void edge(vector<string> a){
        Group g;
        CO(i){
            g[1<<i]=&solve(a[i],{a[i]});
            LOOP(j,i)g[(1<<i)+(1<<j)]=&solve(a[j]+","+a[i],{a[j],a[i]});
        }
        M=15;
        Mat pol(6,Vec(mesh.n)); Ball moments[6];
        LOOP(i,mesh.n){
            Q r=mesh.grid[i];auto h=profiles(g,r);Vec y(6);
            for(auto& p:angles){
                auto d=assemble(g,h,p);Curvature c(d,r,p.x,true);
                LOOP(b,3){
                    auto t=g[2<<b]->a;
                    int j=2<<((b+1)%3),k=2<<((b+2)%3);
                    Ball f;
                    LOOP(mask,16)if((mask&j)&&!(mask&k)){
                        CO(a)CO(d){
                            f.acc(c.D[a][d].c[mask],c.C[a][d].c[15-mask],false);
                            f.acc(c.C[a][d].c[mask],c.D[a][d].c[15-mask],true);
                        }
                    }
                    Ball factor=Ball(p.w)*Ball(mesh.interp[i][mesh.den])*Ball(Q(1,256));
                    moments[b]+=factor*f;
                    auto& h=p.Y(t.l,-t.m);
                    Ball src;
                    if(t.odd){
                        src.acc(-t.m*h.y[0],c.ric[3][1].c[15-(2<<b)],false);
                        src.acc(h.y[1],c.ric[3][2].c[15-(2<<b)],false);
                    }else{
                        src.acc(p.s*h.y[1],c.ric[0][1].c[15-(2<<b)],false);
                        src.acc(-t.m*h.y[0]/p.s,c.ric[0][2].c[15-(2<<b)],false);
                    }
                    moments[b+3]+=factor*src*Ball((t.odd?Q(1):r-1)/(t.l*(t.l+1)));
                    y[b]+=p.w*c.current(2<<((b+1)%3),2<<((b+2)%3));
                    y[b+3]+=p.w*(t.odd?Q(1):r-1)*project(c,p,15-(2<<b),t.l,-t.m,t.odd,t.odd).back();
                }
            }
            LOOP(b,6)LOOP(j,mesh.n)pol[b][j].add(mesh.interp[i][j],y[b]);
        }
        Vec terms(6),H(3);
        LOOP(i,6){
            LOOP(j,mesh.den)assert(!pol[i][j]);assert(!pol[i].back());
            terms[i]=pol[i][mesh.den]/256;
        }
        LOOP(i,3){
            Id t(a[i+1]);int l=t.l*(t.l+1);
            H[i]=terms[i+3]*transfer(t)*(t.odd?Q(4*l,l-2):Q(-4));
        }
        Ball hs[3];
        LOOP(i,6)moments[i].verify(terms[i]);
        LOOP(i,3){
            Id t(a[i+1]);int l=t.l*(t.l+1);
            hs[i]=moments[i+3]*Ball(transfer(t))*Ball(t.odd?Q(4*l,l-2):Q(-4));
            hs[i].verify(H[i]);
        }
        LOOP(i,3){
            int j=(i+1)%3,k=(i+2)%3;
            Ball final=moments[i];final+=hs[j];final+=Ball(Q(-1))*hs[k];
            final.verify(terms[i]+H[j]-H[k]);
        }
        cout<<"edge "<<seed;
        for(auto& x:terms)cout<<" "<<x;
        for(auto& x:H)cout<<" "<<x;
        LOOP(i,3)cout<<" "<<terms[i]+H[(i+1)%3]-H[(i+2)%3];
        cout<<endl;
    }
    void exterior(vector<string> a){
        for(int i=1;i<=3;i++){
            auto b=a;string key=b[i];b.erase(b.begin()+i);
            auto& t=solve(key,{key});
            auto label=b[0]+","+b[1]+","+b[2];
            int l=t.a.l;auto& u=solve(label,b,l);
            auto name=label+","+key;Q W;
            int n=t.a.w+u.a.w+1;
            // Direct coefficient of the Wronskian in z=1/rho.
            for(int j=0;j<=n;j++)for(int k=0;k<=n-j;k++){
                int m=n-j-k,diff=u.a.w-k-l+j;
                if(t.a.odd){
                    int f=m?4*m*(m%2?-1:1):1;
                    W+=f*diff*l*(l+1)*t.coeff(l,Z,j)*u.coeff(l,Z,k);
                }else{
                    auto p=t.coeff(l,P,j),q=u.coeff(l,P,k),c=t.coeff(l,B,j),d=u.coeff(l,B,k),z=u.coeff(l,A,k);
                    if(!m)W+=2*c*z;
                    if(m==1)W-=4*(c*q-(d-z)*p);
                    W+=((m==0)-(m==2))*diff*(4*p*q-c*d);
                }
            }
            W=W*norm(l,t.a.m);
            cout<<"res "<<name<<" "<<W<<" "<<finite.at(name)<<" "<<(0-W-finite.at(name))/4<<endl;
        }
    }
};
int main(int argc,char** argv){
    flint_set_num_threads(1);high=argc>1;init();
    vector<string> a={"J10","","",""};
    Run run(true,1);
    while(cin>>a[1]>>a[2]>>a[3]){
        cerr<<a[1]<<" "<<a[2]<<" "<<a[3]<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;
        run.edge(a);
    }
    cout<<"verified "<<counted<<" rad256<2^-80 rad512<2^-320"<<endl;
    flint_cleanup_master();return 0;
}
