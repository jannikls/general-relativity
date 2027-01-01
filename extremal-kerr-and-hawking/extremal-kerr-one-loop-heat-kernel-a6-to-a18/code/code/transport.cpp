// Characteristic zero heat transport in the original coordinates.
// A homogeneous polynomial has one denominator and a dense vector of GMP integers.
#include <gmpxx.h>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <cassert>
#include <algorithm>
#include <ctime>
using namespace std;
using Z=mpz_class;
using Q=mpq_class;
constexpr int K=20;
using Power=array<int,4>;
vector<Power> mon[K+1];
int at[21][21][21][21], choose[32][32];
void init(){
    for(int k=0;k<=K;k++)for(int l=0;l<=k;l++)for(int z=0;z<=l;z++)for(int i=0;i<=k-l;i++){
        int j=k-l-i, w=l-z;
        at[i][j][z][w]=mon[k].size();
        mon[k].push_back({i,j,z,w});
    }
    for(int k=0;k<32;k++){
        choose[k][0]=1;
        for(int i=1;i<=k;i++)choose[k][i]=choose[k-1][i]+choose[k-1][i-1];
    }
}
struct Poly{
    int n=0;
    Z den=1;
    vector<Z> a;
    void alloc(int k){
        if(a.empty()){n=k;a.resize(mon[k].size());}
        assert(n==k);
    }
    void reduce(){
        if(a.empty())return;
        Z d=den;
        bool any=false;
        for(auto &x:a)if(x!=0){
            any=true;
            mpz_gcd(d.get_mpz_t(),x.get_mpz_t(),d.get_mpz_t());
            if(d==1)break;
        }
        if(!any){a.clear();den=1;return;}
        if(d>1){den/=d;for(auto &x:a)if(x!=0)x/=d;}
    }
    Z adjust(const Z &d){
        if(d==den)return 1;
        Z g=gcd(den,d), f=d/g, h=den/g;
        if(f!=1){for(auto &x:a)if(x!=0)x*=f;den*=f;}
        return h;
    }
    void scale(const Q &q){
        den*=q.get_den();
        for(auto &x:a)if(x!=0)x*=q.get_num();
        reduce();
    }
    void add(const Poly &p,int s=1){
        if(p.a.empty())return;
        alloc(p.n);
        Z m=s*adjust(p.den);
        for(size_t i=0;i<a.size();i++)if(p.a[i]!=0)a[i]+=m*p.a[i];
    }
    void mac(const Poly &p,const Poly &q,int s=1){
        if(p.a.empty()||q.a.empty())return;
        alloc(p.n+q.n);
        Z m=s*adjust(p.den*q.den), tmp;
        for(size_t i=0;i<p.a.size();i++)if(p.a[i]!=0){
            auto u=mon[p.n][i];
            tmp=p.a[i]*m;
            for(size_t j=0;j<q.a.size();j++)if(q.a[j]!=0){
                auto v=mon[q.n][j];
                int h=at[u[0]+v[0]][u[1]+v[1]][u[2]+v[2]][u[3]+v[3]];
                mpz_addmul(a[h].get_mpz_t(),tmp.get_mpz_t(),q.a[j].get_mpz_t());
            }
        }
    }
    Poly diff(int i)const{
        Poly r;
        if(!n||a.empty())return r;
        r.alloc(n-1);r.den=den;
        for(size_t j=0;j<a.size();j++)if(a[j]!=0){
            auto e=mon[n][j];int k=e[i]--;
            if(k)r.a[at[e[0]][e[1]][e[2]][e[3]]]=a[j]*k;
        }
        return r;
    }
    Q value()const{
        if(a.empty())return 0;
        assert(n==0);
        Q q(a[0],den);q.canonicalize();return q;
    }
};
using Jet=array<Poly,K+1>;
struct Rational{
    using Term=array<long,3>;
    vector<Term> p[2];
    void read(istream &f){
        for(auto &l:p){int n; f>>n;assert(f);l.resize(n);for(auto &t:l)f>>t[0]>>t[1]>>t[2];}
    }
    Jet expand(Q r,Q y,int k)const{
        array<Q,32> R,Y;R[0]=Y[0]=1;
        for(int i=1;i<32;i++){R[i]=r*R[i-1];Y[i]=y*Y[i-1];}
        Jet h[2],f;
        for(int b:{0,1})for(auto [i,j,v]:p[b])if(v)
            for(int u=0;u<=i;u++)for(int w=0;w<=j&&u+w<=k;w++){
                Q q=v*choose[i][u]*choose[j][w]*R[i-u]*Y[j-w];
                auto &t=h[b][u+w];t.alloc(u+w);
                Z m=t.adjust(q.get_den());
                t.a[at[u][w][0][0]]+=m*q.get_num();
            }
        Q c=1/h[1][0].value();
        for(int l=0;l<=k;l++){
            f[l].add(h[0][l]);
            for(int j=1;j<=l;j++)f[l].mac(h[1][j],f[l-j],-1);
            f[l].scale(c);
        }
        return f;
    }
};
using Mat=vector<Jet>;
Jet H[16],P[4],F[4];
int D;
void eikonal(const Mat &g){
    for(int i=0;i<4;i++){
        P[i]=Jet{};F[i]=Jet{};
        P[i][1].alloc(1);
        for(int j=0;j<4;j++){
            Q z=g[4*i+j][0].value();
            Z m=P[i][1].adjust(z.get_den());
            Power e{};e[j]=1;
            P[i][1].a[at[e[0]][e[1]][e[2]][e[3]]]=z.get_num()*m;
        }
    }
    // F = g^{-1} d sigma. The uncomputed degree k of sigma
    // contributes exactly 2(k-1) sigma_k to (d sigma)^2 - 2 sigma.
    for(int k=2;k<=D+2;k++){
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)
            for(int l=1;l<=k-2;l++)F[i][k-1].mac(H[4*i+j][l],P[j][k-1-l]);
        if(k>2){
            Poly v;
            for(int i=0;i<4;i++)for(int l=1;l<=k-2;l++)v.mac(P[i][l],F[i][k-l]);
            v.scale(Q(-1,2*k-2));
            for(int i=0;i<4;i++)P[i][k-1]=v.diff(i);
        }
        for(int i=0;i<4;i++){
            for(int j=0;j<4;j++)F[i][k-1].mac(H[4*i+j][0],P[j][k-1]);
            F[i][k-1].reduce();
        }
    }
    for(int i=0;i<4;i++){
        Power e{};e[i]=1;
        assert(F[i][1].a[at[e[0]][e[1]][e[2]][e[3]]]==F[i][1].den);
    }
}
vector<Q> solve(int m,const Mat &L){
    int z=m*m;
    Mat T(z),prev(z);
    for(int k=0;k<=D;k++){
        Poly h;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int l=0;l<=k;l++)
            h.mac(H[4*i+j][l],P[i][k-l+1].diff(j));
        for(int a=0;a<z;a++){
            auto &v=T[a][k];
            if(a%(m+1)==0)v.add(h);
            for(int i=0;i<4;i++)for(int l=0;l<k;l++)v.mac(L[i*z+a][l],P[i][k-l]);
            v.scale(Q(1,2));
            if(k==0)assert(v.value()==(a%(m+1)==0?2:0));
        }
    }
    vector<Q> out;
    for(int n=0;n<=D/2;n++){
        int d=D-2*n;
        Mat a(z);
        for(int k=0;k<=d;k++){
            for(int u=0;u<m;u++)for(int v=0;v<m;v++){
                int b=u*m+v;
                auto &h=a[b][k];
                if(n+k==0){if(u==v){h.alloc(0);h.a[0]=1;} continue;}
                if(n){
                    for(int i=0;i<4;i++)for(int l=0;l<=k;l++){
                        auto dp=prev[b][k+2-l].diff(i);
                        for(int j=0;j<4;j++)if(!H[4*i+j][l].a.empty())
                            h.mac(H[4*i+j][l],dp.diff(j));
                    }
                    for(int w=0;w<m;w++)for(int l=0;l<=k;l++){
                        const auto &p=prev[w*m+v];
                        h.mac(L[4*z+u*m+w][l],p[k-l]);
                        for(int i=0;i<4;i++){
                            const auto &op=L[i*z+u*m+w][l];
                            if(!op.a.empty())h.mac(op,p[k+1-l].diff(i));
                        }
                    }
                }
                for(int l=1;l<=k;l++){
                    for(int i=0;i<4;i++)h.mac(F[i][l+1],a[b][k-l].diff(i),-1);
                    for(int w=0;w<m;w++)h.mac(T[u*m+w][l],a[w*m+v][k-l],-1);
                }
                h.scale(Q(1,n+k));
            }
        }
        prev.swap(a);
        Q trace;
        for(int i=0;i<m;i++)trace+=prev[i*(m+1)][0].value();
        if(n==1)assert(trace==0);
        out.push_back(trace);
    }
    return out;
}
int main(int argc,char **argv){
    init();D=2*(argc>1?atoi(argv[1]):9);assert(D<=18&&D>=4);
    ifstream in("data/inputs/operator.txt");
    Rational op[197];for(auto &x:op)x.read(in);
    Q r,y;
    while(cin>>r>>y){
        r.canonicalize();y.canonicalize();
        assert(r!=1&&r*r!=y*y);
        auto start=clock();
        Mat g(16);
        for(int i=0;i<16;i++){g[i]=op[i].expand(r,y,0);H[i]=op[i+16].expand(r,y,D);}
        eikonal(g);
        cout<<r<<" "<<y;
        int j=32;
        for(int m:{1,4,4}){
            Mat L(5*m*m);
            for(auto &x:L)x=op[j++].expand(r,y,D);
            for(auto q:solve(m,L))cout<<" "<<q;
        }
        cout<<endl;
        cerr<<r<<" "<<y<<" "<<double(clock()-start)/CLOCKS_PER_SEC<<" s"<<endl;
    }
}
