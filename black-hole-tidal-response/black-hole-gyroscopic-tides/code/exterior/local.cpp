// Alternative construction of the edge data. No matching fields, moments,
// upper responses or fluxes are read. Only the harmonic labels enter.
#include "boundary.hpp"
const int K=4,P=5,D=8,points=36;
Row nodes;
Table weights;
int seed;
map<string,Field> store;
Row mul(const Row& a,const Row& b){
    Row c(a.size()+b.size()-1);
    for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)c[i+j].mac(a[i],b[j]);
    return c;
}
void init(){
    setup();
    for(int j=0;j<points;j++)nodes.push_back(1-sample(j));
    // Weights return Taylor coefficients of d^P (2-d)^D times the input, d=1-z.
    for(int j=0;j<points;j++){
        Row c=coefficients(nodes,j);
        for(auto& x:c)x=x*powr(nodes[j],P)*powr(2-nodes[j],D);
        weights.push_back(c);
    }
}
Row localBasis(int i){
    Row r={1,2,1};
    for(int j=0;j<i+2;j++)r=mul(r,{1,-1});
    return r;
}
Triple at(int i,F z){
    F d=1-z;
    return {powr(d,i),i*z*powr(d,i-1),i*z*((i-1)*z*powr(d,i-2)-powr(d,i-1))};
}
long fact(int n){return n?n*fact(n-1):1;}
F linear(string id,int l){
    int m=stoi(id.substr(2)),a=abs(m);
    // Leading E has unit highest plane monomial. Leading A_ζ or
    // A_bar is one at its lowest power, by the external convention.
    F even=((l-a)/2)%2?-1:1;
    F d=F(1L<<l)*fact(l)*fact(l)/fact(2*l);
    if(id[0]=='E')return -2*even*d*(l+1)/(l-1);
    // At a pole Y ~ t^|m| p(1).  A_y=s Y', so the leading coefficient
    // is -|m|p(1) (or p'(1) when m=0).
    F y=0,dy=0,c=1;
    for(int j=l-a;j>=0;j-=2){
        y+=c;dy+=j*c;if(j>=2)c=-c*j*(j-1)/((l-a-j+2)*(l+a+j-1));
    }
    F amp=m?-1/(m*y):2/dy;
    return amp*F(1L<<(l+1))*fact(l-1)*fact(l+2)/fact(2*l);
}
const Field& generate(vector<string> a){
    auto id=name(a);
    if(store.count(id))return store.at(id);
    Field f(a);f.w=0;
    bool pair=a.size()==2;
    bool spin=a[0]=="J10";
    Bundle u;
    if(pair)u={{1,&generate({a[0]})},{2,&generate({a[1]})}};
    doing=id;
    vector<map<int,Row>> rhs;
    for(int j=0;j<points;j++)rhs.push_back(source<4>(u,f,sample(j)));
    for(int l=pair?abs(f.m):f.d;l<=f.d;l++){
        Lnow=l;auto var=f.vars(l);int nv=var.size();
        if(!nv)continue;
        int lo=spin&&f.odd?-1:0,n=K-lo+1;
        System sys(n*nv);
        int neq=symbol(0,l,f.odd,var[0])[0].size();
        vector<Table> eq(points,Table(neq,Row(sys.width+1)));
        for(int j=0;j<points;j++){
            auto& src=rhs[j][l];src.resize(neq);
            for(int i=0;i<neq;i++)eq[j][i].back()=-src[i];
            for(int h=0;h<nv;h++)for(int k=lo;k<=K;k++){
                auto& s=symbol(j,l,f.odd,var[h]);Triple b=at(k,sample(j));
                for(int i=0;i<neq;i++)SP(w)eq[j][i][(K-k)*nv+h].mac(s[w][i],b[w]);
            }
        }
        for(int d=0;d<=P+K-2;d++)for(int i=0;i<neq;i++){
            Row b(sys.width+1);
            for(int j=0;j<points;j++)for(int k=0;k<=sys.width;k++)b[k].mac(weights[j][d],eq[j][i][k]);
            F c=b.back();b.pop_back();sys.feed(b,c);
        }
        if(!pair){
            Row row(sys.width);
            row[(K-lo)*nv+(spin||f.odd?0:2)]=1;
            sys.feed(row,spin?F(2):linear(id,l));
        }
        if(pair&&seed!=2&&!spin&&l==1&&var[0]==Axial){
            F integral;
            for(int p=0;p<10;p++)
                integral+=sphere[p].w*linear(a[0],u.at(1)->d)*Y(u.at(1)->d,u.at(1)->m,p).y
                    *linear(a[1],u.at(2)->d)*Y(u.at(2)->d,u.at(2)->m,p).H[0];
            Row row(sys.width);row[K*nv]=1;
            sys.feed(row,-3*integral/2);
            cout<<"Komar "<<id<<" "<<-3*integral/2<<endl;
        }
        insist(!sys.inconsistent,"Taylor system");
        if(seed==1&&pair&&l>=abs(u.at(1)->d-u.at(2)->d))for(int col=0;col<sys.width;col++)if(!sys.piv.count(col)){
            Row r(sys.width);r[col]=1;sys.feed(r,F(col+2,7));
        }
        auto x=sys.get();
        for(int h=0;h<nv;h++){
            Row r(K+5);
            for(int k=lo;k<=K;k++){
                auto b=localBasis(k);
                for(size_t j=0;j<b.size();j++)r[j].mac(b[j],x[(K-k)*nv+h]);
            }
            if(any_of(r.begin(),r.end(),[](auto& c){return bool(c);}))f.numer[{var[h],l}]=r;
        }
    }
    return store.emplace(id,std::move(f)).first->second;
}
Triple localEdge(const vector<string>& a){
    Bundle u;
    for(int i=0;i<4;i++){
        u[1<<i]=&generate({a[i]});
        for(int j=0;j<i;j++)u[(1<<i)+(1<<j)]=&generate({a[j],a[i]});
    }
    array<Row,6> poly;for(auto& r:poly)r.resize(points);
    for(int j=0;j<points;j++){
        auto v=edgeSample(u,sample(j));
        for(int i=0;i<6;i++)for(int k=0;k<points;k++)poly[i][k].mac(weights[j][k],v[i]);
    }
    Triple h,flux;
    doing=name(a);
    for(int i=0;i<6;i++){
        insist(!poly[i].back(),"degree overflow "+to_string(i));
        for(int j=0;j<P;j++)insist(!poly[i][j],"singular edge");
    }
    SP(i){
        const auto& t=*u.at(2<<i);int l=t.d,lam=l*(l+1);
        F b=linear(a[i+1],l),v=poly[i+3][P]/(1<<D);
        h[i]=t.odd?4*lam*b*v/(lam-2):-4*b*v;
    }
    SP(i)flux[i]=poly[i][P]/(1<<D)+h[(i+1)%3]-h[(i+2)%3];
    return flux;
}
int main(){
    flint_set_num_threads(1);init();
    vector<string> a={"J10","","",""};
    vector<vector<string>> list;
    while(cin>>a[1]>>a[2]>>a[3])list.push_back(a);
    map<string,Triple> base;
    for(seed=0;seed<3;seed++){
        store.clear();
        for(auto& row:list){
            a=row;string key=name(a);auto g=localEdge(a);
            if(!seed)base[key]=g;
            if(seed==1)insist(base.at(key)==g,"allowed free solution dependence");
            if(seed==2)insist(base.at(key)!=g,"missing dipole control");
            cout<<"local "<<key<<" "<<seed;for(auto& x:g)cout<<" "<<x;cout<<endl;
            cerr<<"horizon "<<key<<" "<<seed<<" cpu "<<clock()/double(CLOCKS_PER_SEC)<<endl;
            if(seed==2)break;
        }
    }
}
