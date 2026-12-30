#include "partial.hpp"
using Bundle=map<int,const Field*>;
map<string,Field> data4;
string doing;
int Lnow;
void insist(bool ok,string msg){
    if(!ok){cerr<<doing<<" l="<<Lnow<<" "<<msg<<endl;abort();}
}
struct System {
    int width;
    map<int,Row> piv;
    bool inconsistent=false;
    explicit System(int n):width(n){}
    void feed(Row v,F rhs){
        v.push_back(rhs);
        for(int i=0;i<width;i++)if(v[i]){
            if(!piv.count(i)){
                F c=1/v[i];for(int j=i;j<=width;j++)v[j]=v[j]*c;
                piv[i]=std::move(v);return;
            }
            auto& e=piv.at(i);F c=-v[i];
            for(int j=i+1;j<=width;j++)v[j].mac(c,e[j]);
        }
        if(v.back())inconsistent=true;
    }
    Row get()const{
        Row x(width);
        for(int i=width-1;i>=0;i--)if(piv.count(i)){
            auto& a=piv.at(i);x[i]=a.back();
            for(int j=i+1;j<width;j++)x[i]-=x[j]*a[j];
        }
        return x;
    }
};
using Cache=tuple<int,int,int,int>; // radial node, ell, sector, variable
map<Cache,Table> symbols;
F sample(int i){return F(1,i+2);}
const Table& symbol(int j,int ell,bool odd,int f){
    int m=(f==Cross||f==Axial)?(ell+1)%2:ell%2;
    Cache key{j,ell,odd,f};
    if(symbols.count(key))return symbols.at(key);
    Table b;
    SP(i){
        array<Jet<2>,8> a;Triple r={};r[i]=1;
        insert(a,1,f,ell,m,0,r);
        Einstein<2> g(a,sample(j),sphere[0].x,true);
        b.push_back(project(g,1,ell,m,0,odd,true));
    }
    return symbols[key]=b;
}
template<int N> array<Jet<N>,8> assemble(const Bundle& u,const map<int,Values>& vals,int p){
    array<Jet<N>,8> v;for(auto [b,f]:u)load(v,b,vals.at(b),f->m,p);
    return v;
}
map<int,Values> evaluate(const Bundle& u,F z){
    map<int,Values> v;for(auto [b,f]:u)v[b]=evaluate(*f,z);return v;
}
template<int N> map<int,Row> source(const Bundle& u,const Field& a,F z){
    map<int,Row> out;if(!u.size())return out;
    auto vals=evaluate(u,z);
    for(int p=0;p<10;p++){
        auto v=assemble<N>(u,vals,p);Einstein<N> g(v,z,sphere[p].x,true);
        for(int l=abs(a.m);l<=a.d;l++)if(a.vars(l).size()){
            Row b=project(g,N-1,l,a.m,p,a.odd,false);
            Row& c=out[l];c.resize(b.size());
            for(size_t i=0;i<c.size();i++)c[i].mac(b[i],sphere[p].w);
        }
    }
    for(auto& [l,r]:out){
        F n=norm2(l,a.m);for(auto& x:r)x=x/n;
    }
    return out;
}
string name(const vector<string>& a,char sep='_'){
    string k;for(auto& x:a){if(k.size())k+=sep;k+=x;}return k;
}
const Field& solve4(vector<string> a);
Bundle lower(const vector<string>& a){
    Bundle u;
    int mask=(1<<a.size())-1;
    for(int i=1;i<mask;i++){if(i==14)continue;
        vector<string> sub;
        for(int j=0;j<int(a.size());j++)if(i&(1<<j))sub.push_back(a[j]);
        u[i]=&solve4(sub);
    }
    return u;
}
int mismatches=0;
const Field& solve4(vector<string> a){
    string id=name(a);
    if(data4.count(id))return data4.at(id);
    auto u=lower(a);
    Field f(a);int n=f.length(),m=f.m;
    doing=id;
    bool small=a.size()<3&&id!="J10_J10";
    int count=n+((!small&&m==0&&f.odd)?10:2);
    vector<map<int,Row>> rhs;
    for(int j=0;j<count;j++){
        F z=sample(j);
        rhs.push_back(a.size()==3?source<8>(u,f,z):source<4>(u,f,z));
    }
    for(int l=abs(m);l<=f.d;l++){
        Lnow=l;auto var=f.vars(l);int num=var.size();
        if(!num)continue;
        int logN=(l==1&&var[0]==Axial&&!small)?6:0;
        System sys(n*num+logN);
        map<int,Row> ref;
        for(int v:var)ref[v]=convert(id,v,l,m);
        for(int j=0;j<count;j++){
            auto& b=rhs[j][l];
            b.resize(symbol(j,l,f.odd,var[0])[0].size());
            Table rows(b.size(),Row(sys.width));
            for(int k=0;k<n;k++){
                Triple r=basis(f.w,k,sample(j));
                for(int h=0;h<num;h++){
                    auto& block=symbol(j,l,f.odd,var[h]);
                    for(int i=0;i<int(b.size());i++)SP(d)rows[i][h*n+k].mac(r[d],block[d][i]);
                }
            }
            for(int col=0;col<logN;col++){
                auto r=logpart(f.w,col,sample(j));
                auto& s=symbol(j,l,true,Axial);
                SP(i)rows[0][n*num+col].mac(r[i],s[i][0]);
            }
            for(size_t i=0;i<b.size();i++)sys.feed(rows[i],-b[i]);
        }
        if(sys.inconsistent)cerr<<id<<" l="<<l<<" no rational solution, v="<<var[0]<<endl;
        insist(!sys.inconsistent,"inconsistent equations");
        // Free incident coefficient; an exceptional lower moment (l=0,1)
        // is fixed by the same asymptotic convention on the two sides.
        for(int j:{f.w-l,f.w+l+1}){
            if(j<0||j>=n||int(sys.piv.size())==sys.width)continue;
            if(var[0]!=Phi&&var[0]!=Axial)continue;
            if(j==f.w+l+1&&l>=2)continue;
            Row v(sys.width);
            for(int i=j;i>=0;i-=2)v[i]=(j-i)/2+1;
            F pin=small&&j<10?ref[var[0]][j]:F(0);
            auto copy=sys;copy.feed(v,pin);
            if(!copy.inconsistent)sys=std::move(copy);
        }
        insist(logN || int(sys.piv.size())==sys.width,"unfixed modes "+to_string(sys.width-sys.piv.size()));
        auto x=sys.get();
        if(logN){
            f.logs=Row(x.end()-logN,x.end());
            cout<<"dipole "<<id;for(auto& c:f.logs)cout<<" "<<c;cout<<endl;
        }
        for(int h=0;h<num;h++){
            Row r(x.begin()+h*n,x.begin()+h*n+n);
            int v=var[h];
            if(small)for(int j=0;j<10;j++)if(expansion(r,j)!=ref[v][j]){
                cerr<<"mismatch "<<id<<" l="<<l<<" var="<<v<<" z^"<<j<<" "<<expansion(r,j)<<" vs "<<ref[v][j]<<endl;
                mismatches++;break;
            }
            if(any_of(r.begin(),r.end(),[](auto& x){return bool(x);}))f.numer[{v,l}]=r;
        }
    }
    cerr<<"4D "<<id<<" modes "<<f.numer.size()<<" cpu "<<clock()/double(CLOCKS_PER_SEC)<<endl;
    return data4.emplace(id,std::move(f)).first->second;
}
template<int N> int ricCheck(const Bundle& u,F z,int p,bool mutate){
    auto v=assemble<N>(u,evaluate(u,z),p);
    if(mutate)v[0].dd[1][1].v[N-1]+=1;
    Einstein<N> g(v,z,sphere[p].x,true);
    int num=0;
    ST(i)for(int j=i;j<4;j++)for(int b=0;b<N;b++)if(g.ric[i][j].v[b]){
        if(!mutate&&num==0)cerr<<"Ricci "<<i<<" "<<j<<" mask "<<b<<" "<<g.ric[i][j].v[b]<<endl;
        num++;
    }
    return num;
}
