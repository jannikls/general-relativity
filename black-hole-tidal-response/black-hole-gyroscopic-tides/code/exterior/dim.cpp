// Dimensional recurrence. The generic-dimensional geometric tape, its
// differential and the angular pairing are adapted from the companion scheme calculation.
#include "integral.hpp"
#include <memory>
#include <functional>
using Family=map<int,const Mode*>;
int depth=10;
map<Key,Indicial> kernel;
map<string,Mode> solved;
int spinQ=3,tensorQ=0;
string run;
void guard(bool ok,string msg){if(!ok){cerr<<run<<" "<<msg<<endl;abort();}}
Q dot(const Vec& a,const Vec& b){
    Q x;for(size_t i=0;i<a.size();i++)x+=a[i]*b[i];return x;
}
// Use minimum-valuation elimination and retain the whole left obstruction.
// A possible uniform acceleration is determined from that obstruction.
struct Trial{Vec x,err;};
Trial resolve(const Mode& a,int n,const Vec& source,char kind,Q impulse){
    auto& p=kernel.at(Key(a.d,a.m,a.odd));
    Q j=a.w-n*s;
    Mat mat=p.flat[0];
    int cols=a.basis.size();
    for(int i=0;i<int(mat.size());i++)for(int l=0;l<cols;l++)
        mat[i][l]+=j*(p.flat[1][i][l]+j*p.flat[2][i][l]);
    mat.insert(mat.end(),p.gauge.begin(),p.gauge.end());
    Vec rhs=source;rhs.resize(mat.size());
    Mat orig=mat;Vec check=rhs;
    vector<int> freeCols,pivot;
    int rows=mat.size(),r=0;
    for(int c=0;c<cols;c++){
        int b=r;for(int u=r;u<rows;u++)if(mat[u][c].v<mat[b][c].v)b=u;
        if(mat[b][c].zero()){
            guard(mat[b][c].cut>=3,"ambiguous pivot");
            freeCols.push_back(c);continue;
        }
        swap(mat[r],mat[b]);swap(rhs[r],rhs[b]);
        Q scale=mat[r][c].inv();
        for(int l=c+1;l<cols;l++)mat[r][l]=mat[r][l]*scale;
        rhs[r]=rhs[r]*scale;
        for(int i=r+1;i<rows;i++){
            const Q& x=mat[i][c];if(x.v==inf)continue;
            for(int l=c+1;l<cols;l++)mat[i][l]+= -x*mat[r][l];
            rhs[i]+= -x*rhs[r];
        }
        pivot.push_back(c);r++;
    }
    auto back=[&](int seed){
        Vec v(cols);if(seed>=0)v[seed]=1;
        for(int i=r-1;i>=0;i--){
            Q z=seed<0?rhs[i]:Q();
            for(int l=pivot[i]+1;l<cols;l++)z+= -mat[i][l]*v[l];
            v[pivot[i]]=z;
        }
        return v;
    };
    Vec x=back(-1);
    auto add=[&](const Vec& v,Q q){for(int i=0;i<cols;i++)x[i]+=q*v[i];};
    auto index=[&](int f,int degree){
        for(int i=0;i<cols;i++){
            auto b=a.basis[i];if(f==b.field&&b.l+b.r==degree)return i;
        }
        return -1;
    };
    for(int c:freeCols){
        Vec v=back(c);
        auto b=a.basis[c];
        if(kind=='J'&&n==1){add(v,1/v[index(B,1)]);continue;}
        if(!n&&kind){
            int id=kind=='B'?index(a.m<0?D:B,abs(abs(a.m)-1)):kind=='E'?index(U,a.d):index(T,abs(a.m));
            if(kind=='T'&&b.field==U)continue;
            if(kind=='E'&&b.field!=U)continue;
            guard(id>=0&&!v[id].zero(),"bad normalization");add(v,1/v[id]);continue;
        }
        guard(!n||n==1,"unexpected homogeneous branch n="+to_string(n));
        Vec weight(cols);
        for(int i=0;i<cols;i++)for(int l=0;l<cols;l++){
            if(v[l].zero())continue;
            auto [fi,li,ri]=a.basis[i];auto [fl,ll,rl]=a.basis[l];
            if(fi==U&&fl==U)weight[i]+=v[l]*moment(li+rl);
            if(fi>=B&&fl>=B){
                int degree=(li+ri+ll+rl)/2;
                weight[i]+=v[l]*((fi==fl?2*moment(degree):Q())-moment(degree+1));
            }
        }
        Q norm=dot(weight,v);
        if(!norm.zero())add(v,-dot(weight,x)/norm);
        if(!n&&b.field==U&&a.w==1)add(v,impulse);
        if(kind=='Q'&&n==1){
            guard(b.l==1&&b.r==1&&(b.field==T||b.field==U),"JJ column");
            add(v,b.field==T?tensorQ:spinQ);
        }
    }
    Vec errs;
    for(int i=0;i<rows;i++)errs.push_back(dot(orig[i],x)-check[i]);
    return {x,errs};
}
bool valid(const Vec& err){for(auto& u:err)if(u.v<2)return false;return true;}
void demand(const Vec& err,int n){
    for(size_t i=0;i<err.size();i++)if(err[i].v<2){
        cerr<<"row "<<i<<" valuation "<<err[i].v<<" cut "<<err[i].cut<<endl;
        guard(false,"residual n="+to_string(n));
    }
}
const Mode& make(string label,Family src={},int full=1){
    if(solved.count(label))return solved.at(label);
    int w=0,m=0,d=0;bool odd=false;
    char kind=0;
    if(src.empty()){
        kind=label[0];w=d=label[1]-'0';m=stoi(label.substr(2));
        if(kind=='J')w=-1;
        odd=kind=='J'||kind=='B';
    }else{
        for(auto [b,u]:src)if(!(b&(b-1))){w+=u->w;m+=u->m;d+=u->d;odd^=u->odd;}
        if(w==-2)kind='Q';
    }
    run=label;Mode a(d,m,odd);a.w=w;
    auto& p=kernel.try_emplace(Key(d,m,odd),a).first->second;
    vector<Geometry> grid;
    for(int t=2;t<p.pts+2;t++){
        grid.emplace_back(depth*(full+1),t);
        auto& g=grid.back();g.bg(depth);
        for(auto [b,u]:src)u->fill(g,b,depth,t);
    }
    auto step=[&](int n,Q accel){
        Vec rhs;
        for(auto& g:grid){
            g.evaluate(full,n,depth);
            for(int i=odd?8:0;i<(odd?11:8);i++)rhs.push_back(-g.data[g.out[i]][full*depth+n]);
        }
        return resolve(a,n,rhs,kind,accel);
    };
    auto deposit=[&](int n,const Vec& x){
        for(int t=2;t<p.pts+2;t++){
            auto& g=grid[t-2];a.place(g,full,depth,n,t,x);g.evaluate(full,n,depth);
        }
    };
    for(int n=0;n<depth;n++){
        auto tr=step(n,0);
        if(!valid(tr.err)&&n==1&&w==1&&!odd&&abs(m)==1){
            Vec unit=step(0,1).x; // no free projection of the source on the dipole at order zero
            for(size_t j=0;j<unit.size();j++)unit[j]+= -a.rows[0][j];
            deposit(0,unit);
            auto z=step(n,0);
            Q force;int best=inf;
            for(size_t j=0;j<z.err.size();j++){
                Q v=z.err[j]-tr.err[j];if(!v.zero()&&v.v<best){best=v.v;force=-tr.err[j]/v;}
            }
            guard(best<inf,"missing acceleration");
            for(size_t j=0;j<unit.size();j++){
                a.rows[0][j]+=force*unit[j];unit[j]=unit[j]*(force-1);
            }
            deposit(0,unit);tr=step(n,0);
            cout<<"acc "<<label<<" "<<force.str()<<" "<<force.str(1)<<endl;
        }
        demand(tr.err,n);a.rows.push_back(tr.x);deposit(n,tr.x);
        for(auto& g:grid)for(int z:g.out)guard(g.data[z][full*depth+n].v>=2,"tape check n="+to_string(n));
    }
    cerr<<"solved "<<label<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;
    return solved.emplace(label,std::move(a)).first->second;
}
set<string> written;
void writeMode(string label,const Mode& a){
    if(!written.insert(label).second)return;
    for(size_t i=0;i<a.basis.size();i++){
        auto [f,l,r]=a.basis[i];
        if(f>=LL&&f<=T)continue;
        bool any=false;for(auto& v:a.rows){guard(v[i].v>=0,"physical pole "+label);any|=v[i].v==0;}
        if(any){
            cout<<"mode "<<label<<" "<<f<<" "<<l<<" "<<r;
            for(auto& v:a.rows)cout<<" "<<v[i].str();cout<<"\n";
        }
    }
}
Family build(vector<string> in){
    int full=(1<<in.size())-1;Family src;
    for(int mask=1;mask<full;mask++){
        string key;vector<int> bits;
        for(int i=0;i<int(in.size());i++)if((1<<i)&mask){
            if(!key.empty())key+="_";
            key+=in[i];bits.push_back(1<<i);
        }
        Family lower;int k=(1<<bits.size())-1;
        for(int u=1;u<k;u++){
            int b=0;for(int j=0;j<int(bits.size());j++)if(u&(1<<j))b+=bits[j];
            lower[u]=src.at(b);
        }
        if(key.find("J10_J10")!=string::npos)key+=":"+to_string(spinQ)+":"+to_string(tensorQ);
        src[mask]=&make(key,lower,k);
    }
    return src;
}
void calculate(string line){
    istringstream input(line);string x;vector<string> in;
    while(getline(input,x,','))in.push_back(x);
    string testName=in.back();auto& test=make(testName);in.pop_back();
    auto src=build(in);int full=(1<<in.size())-1,W=test.w,m=test.m;
    for(auto [i,u]:src)if(!(i&(i-1))){W+=u->w;m+=u->m;}
    int N=W+1;guard(m==0&&N<depth,"weight");
    run=line;
    auto raw=contract(src,full,test,W,N+1);
    Q pp=-raw[N]/(W*h);
    bool quadratic=in[0]=="J10"&&in[1]=="J10";
    int pair=quadratic?12:6;
    if(!quadratic){
        writeMode(testName,test);
        for(auto [i,u]:src)if(i!=pair){
            string key;for(int j=0;j<int(in.size());j++)if(i&(1<<j))key+=(key.empty()?"":"_")+in[j];
            writeMode(key,*u);
        }
    }
    if(src.count(pair)){
        Mode clean=*src.at(pair);
        string name=in[in.size()-2]+"_"+in.back();
        if(!clean.odd){
            int idx=-1;
            for(size_t i=0;i<clean.basis.size();i++)if(clean.basis[i].field==T){idx=i;break;}
            if(idx>=0)for(int n=0;n<depth;n++){
                Q c=clean.rows[n][idx];
                if(c.v>=0)continue;
                int ell=clean.w-n;
                guard(c.v==-1&&ell>=2&&n>=2,"tensor pole");
                string t="T"+to_string(ell)+to_string(clean.m);
                auto& tt=make(t);Q residue=c.coeff(-1);
                for(size_t i=0;i<tt.basis.size();i++){
                    auto [f,l,r]=tt.basis[i];
                    for(size_t j=0;j<clean.basis.size();j++){
                        auto b=clean.basis[j];
                        if(f==b.field&&l==b.l&&r==b.r)for(int d=n;d<depth;d++)
                            clean.rows[d][j]+= -residue*tt.rows[d-n][i]/h;
                    }
                }
                vector<string> repl(in.begin(),in.end()-2);repl.push_back(t);
                auto sub=build(repl);
                Q v=contract(sub,(1<<repl.size())-1,test,W-n,N+1-n)[N-n];
                pp+=residue*v/((W-n)*h*h);
                cout<<"ct "<<line<<" "<<n<<" "<<residue.str()<<" "<<v.str()<<" "<<v.str(1)<<" "<<v.str(2)<<endl;
                guard(v.v>=1,"TT produces double pole");
            }
        }
        for(auto& row:clean.rows)for(auto& c:row)guard(c.v>=0,"remaining pair pole");
        if(!quadratic)writeMode(name,clean);
    }
    guard(raw[N].v>=0&&pp.v>=-1,"overlap pole");
    if(!quadratic&&testName!="B10")guard(pp.v>=0,"running at first order");
    cout<<"overlap "<<line<<" "<<spinQ<<" "<<tensorQ<<" "<<W<<" "<<raw[N].str()<<" "<<raw[N].str(1)<<" "<<pp.str(-1)<<" "<<pp.str()<<" "<<pp.cut<<endl;
}
int main(){
    flint_set_num_threads(1);
    string line;while(cin>>line>>spinQ>>tensorQ)calculate(line);
}
