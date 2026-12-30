#include "metric.hpp"
using Table=vector<Row>;
using Triple=array<F,3>;
struct Point{
    F x,t,s,w;
    Point(int a,int b):x(b*b-a*a,b*b+a*a),t(2*a*b,b*b+a*a),s(t*t){}
};
vector<Point> sphere;
Row coefficients(const Row& nodes,int i){
    Row p={1};
    for(int j=0;j<int(nodes.size());j++)if(i!=j){
        Row next(p.size()+1);
        for(size_t l=0;l<p.size();l++){
            F x=p[l]/(nodes[i]-nodes[j]);next[l]-=x*nodes[j];next[l+1]+=x;
        }
        p=std::move(next);
    }
    return p;
}
void setup(){
    sphere={{1,2},{2,3},{1,3},{3,4},{1,4},{4,5},{2,5},{3,5},{1,5},{5,6}};
    Row nodes;for(auto& p:sphere)nodes.push_back(p.x*p.x);
    for(int i=0;i<int(nodes.size());i++){
        auto r=coefficients(nodes,i);
        for(size_t j=0;j<r.size();j++)sphere[i].w+=r[j]/(2*j+1);
    }
    sphere.emplace_back(3,7);sphere.emplace_back(5,8);
}
enum Var {Phi,Lapse,Size,Cross,Radial,Axial};
struct Ylm{
    F y,d,dd,ddd;Triple S,X,H;
    Ylm(int ell,int m,const Point& p){
        int a=abs(m);F x=p.x,s=p.s;
        // Y=(sin theta)^|m| times a monic polynomial in cos theta.
        F u=0,v=0,c=1;
        for(int j=ell-a;j>=0;j-=2){
            u+=c*powr(x,j);if(j)v+=j*c*powr(x,j-1);
            if(j>=2)c=-c*j*(j-1)/((ell-a-j+2)*(ell+a+j-1));
        }
        y=powr(p.t,a)*u;d=powr(p.t,a)*v-a*x*y/s;
        F b=ell*(ell+1)-m*m/s;
        dd=(2*x*d-b*y)/s;
        ddd=(4*x*dd+(2-b)*d+2*m*m*x*y/(s*s))/s;
        S={y,d,dd};X={m*y/s,m*(d+2*x*y/s)/s,m*(dd+4*x*d/s+(2/s+8*x*x/(s*s))*y)/s};
        H={s*d,s*dd-2*x*d,s*ddd-4*x*dd-2*d};
    }
};
map<tuple<int,int,int>,Ylm> harmonics;
const Ylm& Y(int l,int m,int p){
    return harmonics.try_emplace({l,m,p},l,m,sphere[p]).first->second;
}
template<int N> void insert(array<Jet<N>,8>& data,int mask,int f,int l,int m,int p,const Triple& r){
    const Ylm& y=Y(l,m,p);
    auto piece=[&](int i,const Triple& a){
        auto& t=data[i];
        t.a.v[mask].mac(a[0],r[0]);
        t.d[0].v[mask].mac(a[0],r[1]);t.d[1].v[mask].mac(a[1],r[0]);t.d[2].v[mask].mac(m*a[0],r[0]);
        t.dd[0][0].v[mask].mac(a[0],r[2]);t.dd[1][1].v[mask].mac(a[2],r[0]);t.dd[2][2].v[mask].mac(m*m*a[0],r[0]);
        t.dd[0][1].v[mask].mac(a[1],r[1]);t.dd[1][0].v[mask]=t.dd[0][1].v[mask];
        t.dd[0][2].v[mask].mac(m*a[0],r[1]);t.dd[2][0].v[mask]=t.dd[0][2].v[mask];
        t.dd[1][2].v[mask].mac(m*a[1],r[0]);t.dd[2][1].v[mask]=t.dd[1][2].v[mask];
    };
    if(f==Cross||f==Axial){
        piece(f==Cross?3:6,y.X);piece(f==Cross?4:7,y.H);
    }else piece(f==Radial?5:f,y.S);
}
struct Field{
    int w=0,m=0,d=0;
    bool odd=false;
    map<pair<int,int>,Row> numer;
    Row logs;
    Field()=default;
    Field(vector<string> legs){
        for(string a:legs){
            d+=a[1]-'0';w+=a[0]=='J'?-1:(a[1]-'0');m+=stoi(a.substr(2));odd^=a[0]!='E';
        }
    }
    int length()const{return w+8;}
    vector<int> vars(int ell)const{
        if((ell+m)%2==0){
            if(odd)return ell?vector<int>{Radial}:vector<int>{};
            return ell>=2?vector<int>{Phi,Lapse,Size}:vector<int>{Phi,Lapse};
        }
        if(odd)return {Axial};
        return ell>=2?vector<int>{Cross}:vector<int>{};
    }
};
F expansion(const Row& p,int n){
    F v;for(int j=0;2*j<=n;j++)if(n-2*j<int(p.size()))v+=(j+1)*p[n-2*j];
    return v;
}
Triple basis(int w,int n,F z){
    F k=1-z*z,y=powr(z,n)/(k*k),a=w-n-4*z*z/k;
    return {y,a*y,(a*a+8*z*z/(k*k))*y};
}
// The two l=1 homogeneous shifts are 1/(rho-1) and
// (rho+1)^3/(rho-1). Differentiating a logarithmic multiplier
// only needs derivatives of the logarithm in the on-shell residual.
Triple logpart(int w,int col,F z){
    int d=(col%2)*3,sign=col<2?1:col<4?-1:0;
    F y=powr(z,w+2-d)*powr(1+z,d)/(1-z);
    F a=d/(1+z)-1/(1-z),b=1/(1+sign*z);
    return {0,y*b,y*b*(2*a-1+sign*z*b)};
}
using Values=map<pair<int,int>,Triple>;
Values evaluate(const Field& f,F z){
    Values val;
    for(auto& [key,v]:f.numer){
        Triple r={};
        for(int n=0;n<int(v.size());n++)if(v[n]){
            auto a=basis(f.w,n,z);SP(i)r[i].mac(a[i],v[n]);
        }
        val.emplace(key,r);
    }
    for(int col=0;col<int(f.logs.size());col++){
        auto v=logpart(f.w,col,z);
        SP(i)val[{Axial,1}][i].mac(v[i],f.logs[col]);
    }
    return val;
}
template<int N> void load(array<Jet<N>,8>& u,int b,const Values& v,int m,int p){
    for(auto& [k,r]:v)insert(u,b,k.first,k.second,m,p,r);
}
// Project the Einstein source on the scalar and vector harmonics.
// For the polar blocks R_AB contributes its trace. The discarded equations
// (including the trace-free part) will be checked on the actual metric.
template<int N> Row project(const Einstein<N>& g,int mask,int ell,int m,int p,bool odd,bool single){
    const auto& y=Y(ell,m,p);F s=sphere[p].s;
    auto r=[&](int i,int j){return g.ric[i][j].v[mask];};
    F norm=y.y*y.y;
    auto scalar=[&](F a){return single?a/y.y:a*y.y;};
    bool polar=(ell+m)%2==0;
    auto vectorPart=[&](int a){
        F x=r(a,1),v=r(a,2);
        F c=polar?s*y.d*x+m*y.y*v/s:-m*y.y*x-y.d*v;
        F d=s*y.d*y.d+m*m*norm/s;
        return single?c/(polar?d:-d):c/((polar?1:-1)*ell*(ell+1));
    };
    if(!polar)return {vectorPart(odd?3:0)};
    if(odd)return {scalar(r(3,0))};
    Row q={scalar(r(3,3)),scalar(r(0,0)),scalar(s*r(1,1)-r(2,2)/s)};
    if(ell)q.push_back(vectorPart(0));
    return q;
}
F norm2(int l,int m){
    F r;for(int p=0;p<10;p++)r+=sphere[p].w*powr(Y(l,m,p).y,2);
    return r;
}
// Read the reduced-solver coefficients strictly for the incident moments,
// low multipoles and the cross-check of all the other lower coefficients.
struct Datum{int f,a,b;Row c;};
map<string,vector<Datum>> inputs;
map<string,F> point;
void parse(const string& path){
    ifstream in(path);assert(in);
    string s;
    while(getline(in,s)){
        istringstream row(s);string kind,key;row>>kind>>key;
        if(kind=="mode"){
            Datum d;row>>d.f>>d.a>>d.b;
            string q;while(row>>q)d.c.emplace_back(q);
            inputs[key].push_back(d);
        }
        if(kind=="overlap"){
            string q;for(int j=0;j<7;j++)row>>q;
            if(!point.count(key))point[key]=F(q);
        }
    }
}
Row convert(const string& k,int f,int ell,int m){
    Row r(10);if(!inputs.count(k))return r;
    F n=norm2(ell,m);
    for(auto& a:inputs.at(k)){
        int v=a.f<3?a.f:a.f<5?Cross:a.f==9?Radial:Axial;
        if(f!=v)continue;
        F b;
        for(int p=0;p<10;p++){
            auto& g=sphere[p];auto& y=Y(ell,m,p);
            F t=powr(g.t,a.a+a.b)*g.w;
            if(v==Cross||v==Axial){
                int sign=(a.f==3||a.f==10)?1:-1;
                b+=t*(-m*y.y*g.x/g.t+sign*y.d*g.t)/(ell*(ell+1));
            }else b+=t*y.y;
        }
        for(int j=0;j<10;j++)r[j].mac(b/n,a.c[j]);
    }
    return r;
}
