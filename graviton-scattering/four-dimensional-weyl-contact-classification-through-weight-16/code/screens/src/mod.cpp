// Independent truncated Taylor products and row elimination. Single threaded.
#include <algorithm>
#include <array>
// Retain input and certificate checks even under -DNDEBUG.
#define REQUIRE(expr) do { if (!(expr)) { \
    std::cerr << "check failed at line " << __LINE__ << ": " #expr << '\n'; \
    std::exit(EXIT_FAILURE); \
} } while (false)
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using Z=int64_t;
using Vec=array<Z,2>;
using Row=vector<Z>;
using Matrix=vector<Row>;
struct Edge{int kind,i,j;};
using Graph=vector<Edge>;
struct Point{Vec l,t;};
using Points=vector<Point>;
Z P;
Z red(Z x){x%=P; return x<0?x+P:x;}
Z read_big(){
    string s; cin>>s; REQUIRE(!s.empty());
    Z z=0;
    size_t start=s[0]=='-' ? 1 : 0;
    REQUIRE(start<s.size());
    for(char c:s.substr(start)){REQUIRE('0'<=c&&c<='9');z=(z*10+c-'0')%P;}
    return s[0]=='-'?red(-z):z;
}
Z inv(Z x){
    Z z=1; REQUIRE(x);
    for(Z n=P-2;n;n>>=1){if(n&1)z=z*x%P;x=x*x%P;}
    return z;
}
Z det(Matrix M){
    int n=int(M.size());
    Z d=1;
    for(int j=0;j<n;j++){
        int k=j;
        while(k<n&&!M[k][j])k++;
        if(k==n)return 0;
        if(k!=j){swap(M[k],M[j]);d=red(-d);}
        Z v=inv(M[j][j]);d=d*M[j][j]%P;
        for(int i=j+1;i<n;i++){
            Z c=M[i][j]*v%P;
            for(int t=j;t<n;t++)M[i][t]=red(M[i][t]-c*M[j][t]);
        }
    }
    return d;
}
Z wedge(Vec x,Vec y){return red(x[0]*y[1]-x[1]*y[0]);}
Row taylor(Points pts,const vector<int>& h,int degree,const vector<Graph>& G){
    int m=int(pts.size()),e=degree-4*(h[0]-h[1]);
    REQUIRE(e>=0&&e<=16);
    pts[0].l={1,0};pts[1].l={0,1};
    for(int j=0;j<2;j++)for(int k=0;k<2;k++){
        Z z=0;
        for(int i=2;i<m;i++)z=red(z-pts[i].l[j]*pts[i].t[k]);
        pts[j].t[k]=z;
    }
    REQUIRE(wedge(pts[0].t,pts[1].t));
    Vec factors[2][8][8]{};
    for(int t=0;t<2;t++)for(int i=0;i<m;i++)for(int j=0;j<m;j++){
        auto v=[&](int a){return t?pts[a].t:pts[a].l;};
        auto slope=[&](int a)->Vec{
            if(t&&a==0)return pts[1].t;
            if(!t&&a==1)return {-1,0};
            return {0,0};
        };
        factors[t][i][j]={wedge(v(i),v(j)),red(wedge(slope(i),v(j))+wedge(v(i),slope(j)))};
    }
    vector<int> plus,minus;
    for(int i=0;i<m;i++)(h[i]?plus:minus).push_back(i);
    Row row(G.size());
    do{
        do{
            vector<int> a=plus;a.insert(a.end(),minus.begin(),minus.end());
            for(size_t j=0;j<G.size();j++){
                Z coeff[17]={1};
                int top=0;
                for(auto edge:G[j]){
                    auto f=factors[edge.kind][a[edge.i]][a[edge.j]];
                    if(!f[0]&&!f[1]){top=-1;break;}
                    if(f[1]&&top<e)top++;
                    for(int i=top;i>=1;i--)coeff[i]=(coeff[i]*f[0]+coeff[i-1]*f[1])%P;
                    coeff[0]=coeff[0]*f[0]%P;
                }
                if(top==e)row[j]=(row[j]+coeff[e])%P;
            }
        }while(next_permutation(minus.begin(),minus.end()));
    }while(next_permutation(plus.begin(),plus.end()));
    return row;
}
int main(int argc,char** argv){
    REQUIRE(argc==3);
    P=stoll(argv[1]);REQUIRE(100000000<=P&&P<1100000000);
    for(Z d=2;d*d<=P;d++)REQUIRE(P%d);
    mt19937 gen(stoul(argv[2]));
    int N;cin>>N;REQUIRE(cin && N==42);
    cout<<"prime "<<P<<" seed "<<argv[2]<<" sectors "<<N<<"\n";
    int total=0,base=0;
    for(int trial=0;trial<N;trial++){
        int w,m,b,n;cin>>w>>m>>b>>n;
        REQUIRE(cin&&4<=m&&m<=8&&b>=0&&b<=m/2&&n>0&&n<=148&&w>=2*m&&w<=16);
        vector<Graph> G(n);
        for(auto& g:G){
            for(int k=0;k<2;k++){
                int u;cin>>u;REQUIRE(cin&&0<=u&&u<=w);
                for(int t=0;t<u;t++){
                    int i,j;cin>>i>>j;
                    REQUIRE(cin&&0<=i&&i<j&&j<m);
                    g.push_back({k,i,j});
                }
            }
            REQUIRE(int(g.size())==w);
        }
        cout<<w<<" "<<m<<" "<<b<<" "<<n;
        for(int l=0;l<2;l++){
            Matrix M;
            for(int i=0;i<n;i++){
                int degree;cin>>degree;
                vector<int> h(m);
                REQUIRE(cin && degree>=4 && degree<=20);
                int ones=0;
                for(auto& y:h){cin>>y;REQUIRE(cin&&(y==0||y==1));ones+=y;}
                REQUIRE(ones==m-b);
                Points q(m);
                for(int t=2;t<m;t++)cin>>q[t].l[0]>>q[t].l[1]>>q[t].t[0]>>q[t].t[1];
                REQUIRE(cin);
                for(auto& pt:q)for(int j=0;j<2;j++){
                    pt.l[j]=red(pt.l[j]);pt.t[j]=red(pt.t[j]);
                }
                auto r=taylor(q,h,degree,G);
                for(Z z:r){Z y=read_big();REQUIRE(z==y);}
                M.push_back(r);
            }
            Z d=det(M),ref=read_big();
            REQUIRE(d&&d==ref);
            cout<<" "<<d;
        }
        // Reverse the mixed hard assignment: raw eighth, rather than constant.
        vector<int> h(m,1);
        for(int i=m-b;i<m;i++)h[i]=0;
        if(b)swap(h[0],h[m-1]);
        Matrix fresh;
        for(int i=0;i<n;i++){
            Points q(m);
            for(int t=2;t<m;t++)for(int j=0;j<2;j++){
                q[t].l[j]=gen()%P;q[t].t[j]=gen()%P;
            }
            fresh.push_back(taylor(q,h,4,G));
        }
        auto d=det(fresh);
        REQUIRE(d);
        cout<<" "<<d<<endl;
        (w==16?total:base)+=n*(1+(2*b!=m));
    }
    string extra;REQUIRE(!(cin>>extra));
    REQUIRE(total==148&&base==72);
    cout<<"PASS lower "<<base<<" weight16 "<<total<<" archived and reversed fresh"<<endl;
}
