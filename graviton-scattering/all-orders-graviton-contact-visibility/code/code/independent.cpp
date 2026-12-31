// Treat the package graph words as candidate columns only.
// Both hard spinors of BOTH types grow linearly in z, k ~ z^2.
#include <gmpxx.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_mat.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <fstream>
#include <numeric>
#include <random>
#include <sstream>
#include <map>
#include <vector>
#include <set>
#include <stdexcept>
using namespace std;
void test(bool ok){if(!ok) throw runtime_error("invalid witness");}
using Point=array<long,4>;
using K=vector<Point>;
using Word=vector<int>;
using Sum=map<Word,int>;
using Z=mpz_class;
const long moduli[]={1000003,1000033,1000037};
int m,h,d,n,j;
mt19937_64 randomizer;
long small(){return long(randomizer()%63)-31;}
long minor2(Point a,Point b,int l){return a[l]*b[l+1]-a[l+1]*b[l];}
K draw(){
    // Fix two SOFT dotted spinors, solve for their undotted partners.
    K v(m); for(auto &p:v)for(long &u:p)u=small();
    int a=1;while(a==j)++a;
    int b=a+1;while(b==j)++b;
    v[a]={0,0,1,1};v[b]={0,0,1,2};
    for(int u=0;u<2;++u)for(int f=0;f<m;++f)if(f!=a && f!=b){
        v[a][u]+=v[f][u]*(v[f][3]-2*v[f][2]);
        v[b][u]+=v[f][u]*(v[f][2]-v[f][3]);
    }
    return v;
}
K move_pair(K v,long z){
    for(int l=0;l<2;++l){
        long x=z*(v[0][l]-v[j][l]), y=z*(v[0][l+2]+v[j][l+2]);
        v[0][l]+=x;v[j][l]+=x;v[0][l+2]-=y;v[j][l+2]+=y;
    }
    for(int l=0;l<2;l++)for(int r=2;r<4;r++){
        long t=0;for(auto p:v)t+=p[l]*p[r];test(t==0);
    }
    return v;
}
Sum expand(Word g){
    test(int(g.size())==2*m+d); Word charge(m);
    for(int e:g){
        int a=e/8%8,b=e%8;test(0<=e && e<128 && a<b && b<m);
        charge[a]+=(e<64?1:-1);charge[b]+=(e<64?1:-1);
    }
    for(int i=0;i<m;i++)test(charge[i]==(i<h?4:-4));
    // Orbit by adjacent transpositions. An odd stabilizer would kill this column.
    sort(g.begin(),g.end()); Sum basis{{g,1}};vector<Word> pending{g};
    while(pending.size()){
        Word w=pending.back();pending.pop_back();
        for(int i=0;i<m-1;++i)if(i!=h-1){
            auto swapij=[i](int t){return t==i?t+1:t==i+1?t-1:t;};
            int s=basis.at(w);Word u;
            for(int e:w){
                int a=swapij(e/8%8),b=swapij(e%8);
                if(a>b){swap(a,b);s=-s;}
                u.push_back(64*(e/64)+8*a+b);
            }
            sort(u.begin(),u.end());
            auto pos=basis.emplace(u,s);
            test(pos.first->second==s);if(pos.second)pending.push_back(u);
        }
    }
    return basis;
}
// Compute 4-volumes by antisymmetrization over the four vector components.
Z product4(K v,long z){
    K w=move_pair(v,z);Z f=1;
    for(int a=0;a<6;a++)for(int b=a+1;b<6;b++){
        if(a==0 && b==j)continue; // constant included separately
        auto det=[&](K &u){
            array<int,4> p{0,1,2,3};Z sum=0;
            do{
                Z val=1;int l=0;
                for(int r=0;r<6;r++)if(r!=a && r!=b){
                    int q=p[l];for(int c=0;c<l;c++)if(p[c]>q)val=-val;
                    val*=u[r][q/2]*u[r][2+q%2];l++;
                }
                sum+=val;
            }while(next_permutation(p.begin(),p.end()));
            return sum;
        };
        K wm=move_pair(v,-z);Z x=det(w)+det(wm)-2*det(v);
        test(x%2==0);f*=x/2;
    }
    // complementary soft determinant via ordinary elimination over Z
    fmpz_mat_t A;fmpz_mat_init(A,4,4);int r=0;
    for(int i=1;i<6;i++)if(i!=j){
        for(int q=0;q<4;q++)fmpz_set_si(fmpz_mat_entry(A,r,q),v[i][q/2]*v[i][2+q%2]);
        ++r;
    }
    fmpz_t c;fmpz_init(c);fmpz_mat_det_cofactor(c,A);Z u;fmpz_get_mpz(u.get_mpz_t(),c);
    fmpz_clear(c);fmpz_mat_clear(A);return Z(f*u);
}
using Row=vector<Z>;
Z certify(vector<Row>& data,const string& name){
    fmpz_mat_t A;fmpz_mat_init(A,n,n);
    for(int r=0;r<n;r++)for(int s=0;s<n;s++)fmpz_set_mpz(fmpz_mat_entry(A,r,s),data[r][s].get_mpz_t());
    fmpz_t z;fmpz_init(z);fmpz_mat_det_modular(z,A,1);
    Z exact;fmpz_get_mpz(exact.get_mpz_t(),z);
    cout<<name<<" "<<m<<" "<<h<<" "<<d<<" "<<n;
    for(long p:moduli){
        nmod_mat_t Abar;nmod_mat_init(Abar,n,n,p);
        for(int r=0;r<n;r++)for(int s=0;s<n;s++)nmod_mat_entry(Abar,r,s)=mpz_fdiv_ui(data[r][s].get_mpz_t(),p);
        auto u=nmod_mat_det(Abar);
        test(u!=0 && u==fmpz_fdiv_ui(z,p));cout<<" "<<u;
        nmod_mat_clear(Abar);
    }
    cout<<" "<<exact<<endl;
    fmpz_clear(z);fmpz_mat_clear(A);return exact;
}
int main(int argc,char**argv){
    test(argc==3);randomizer.seed(stoul(argv[2]));flint_set_num_threads(1);
    ifstream in(argv[1]);string t,line;int count=0,total=0,F=0;
    set<array<int,3>> used;
    while(in>>t>>m>>h>>d>>n){
        test(t=="class" && used.insert({m,h,d}).second);getline(in,line);
        j=h==m?m-1:h;vector<Sum> cols;
        for(int c=0;c<n;c++){
            getline(in,line);test(line.find("pivot ")==0);
            istringstream entries(line.substr(line.find(':')+1));Word g;int x;
            while(entries>>x)g.push_back(x);
            cols.push_back(expand(g));
        }
        int old;in>>t>>old;test(t=="rank" && old==n);getline(in,line);
        bool blind=m==6&&d==0;
        vector<Row> rows,extra;
        for(int r=0;r<n;r++){
            K v;Z fc;
            do{
                v=draw();fc=1;
                for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int q:{0,2})if(!minor2(v[a],v[b],q))fc=0;
                if(fc!=0 && blind)fc=product4(v,1);
            }while(fc==0);
            Row row(n);
            int stencil[9]={1,-8,28,-56,70,-56,28,-8,1};
            for(int i=-4;i<=4;i++){
                K w=move_pair(v,i);
                long values[128]={};
                for(int l:{0,2}){
                    test(minor2(v[0],v[j],l)==minor2(w[0],w[j],l));
                    for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)
                        values[32*l+8*a+b]=minor2(w[a],w[b],l);
                }
                for(int c=0;c<n;c++){
                    Z a=0,b;
                    for(const auto &term:cols[c]){
                        b=term.second;
                        for(int e:term.first)b*=values[e];
                        a+=b;
                    }
                    row[c]+=stencil[i+4]*a;
                }
            }
            if(all_of(row.begin(),row.end(),[](Z x){return x==0;})){cerr<<"discarded zero row"<<endl;--r;continue;}rows.push_back(row);
            if(blind){
                for(auto &z:row){test(z%40320==0);z/=40320;z*=fc;}
                extra.push_back(row);
            }
        }
        certify(rows,"independent");count++;total+=(h*2==m?1:2)*n;
        if(blind){certify(extra,"degree18");count++;F+=(h*2==m?1:2)*n;}
    }
    test(in.eof()&&count==62&&total==1566&&F==7);
    cout<<"verified "<<count<<" exact, 186 modular determinants; reflected sums "<<total<<" "<<F<<endl;
    flint_cleanup();
}
