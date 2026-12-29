// Radial interval proof for axial kernels. Input balls come from profiles.py.
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <array>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <stdexcept>
#include <algorithm>
using namespace std;
constexpr int prec=112;
void require(bool ok,const string& msg){if(!ok)throw runtime_error(msg);}
struct R {
    arb_t v;
    R(long i=0){arb_init(v);arb_set_si(v,i);}
    explicit R(const string& s,int bits=prec):R(){require(!arb_set_str(v,s.c_str(),bits)&&arb_is_finite(v),"input "+s);}
    R(const R& z):R(){arb_set(v,z.v);}
    R& operator=(const R& z){arb_set(v,z.v);return *this;}
    ~R(){arb_clear(v);}
    bool pos()const{return arb_is_positive(v);}
    R operator-()const{R z;arb_neg(z.v,v);return z;}
    void err(const R& e){arb_add_error(v,e.v);}
};
#define BIN(OP,F) R operator OP(const R& x,const R& y){R z;F(z.v,x.v,y.v,prec);return z;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
R span(const R& a,const R& b){R z;arb_union(z.v,a.v,b.v,prec);return z;}
bool below(const R&a,const R&b){return arb_lt(a.v,b.v);}
R num(istream& f){string t;f>>t;return R(t);}
R line(istream& f){string t;getline(f,t);return R(t);}
constexpr int order=7;
struct Jet{ // Taylor coefficients at x, increment x*t
    array<R,order+1> a;
    R& operator[](int i){return a.at(i);}
    const R& operator[](int i)const{return a.at(i);}
};
Jet operator+(const Jet&a,const Jet&b){Jet z;for(int i=0;i<=order;++i)z[i]=a[i]+b[i];return z;}
Jet operator*(const Jet&a,const R&b){Jet z;for(int i=0;i<=order;++i)z[i]=a[i]*b;return z;}
Jet operator*(const Jet&a,const Jet&b){Jet z;for(int i=0;i<=order;++i)for(int j=0;j<=i;++j)z[i]=z[i]+a[j]*b[i-j];return z;}
Jet operator/(const Jet&a,const Jet&b){Jet z=a;for(int i=0;i<=order;++i){
    for(int j=1;j<=i;++j)z[i]=z[i]-b[j]*z[i-j];
    z[i]=z[i]/b[0];}return z;}
Jet E(const Jet&a){Jet z;for(int i=0;i<order;++i)z[i]=i*a[i]+(i+1)*a[i+1];return z;}
struct Poly{
    R tail;
    array<R,100> c;
    void read(istream& f){tail=line(f);for(auto& u:c)u=line(f);}
    Jet eval(const R&t,const R&r)const{
        Jet y;
        for(int i=99;i>=0;--i){
            for(int j=min(order,99-i);j>0;--j)y[j]=y[j]*t+y[j-1];
            y[0]=y[0]*t+c[i];
        }
        R h=tail,z=1;
        for(int j=0;j<=order;++j){
            y[j].err(h); y[j]=y[j]*z;
            h=h*50;z=z*r;
        }
        return y;
    }
};
struct Fields{Jet D,p,q;};
bool high(const Fields& V,const R& x,const R& inv,int J){
    Jet P=V.p+V.q*inv, f, ED=E(V.D);
    for(int j=1;j<=J;++j){
        if(!P[0].pos())return false;
        Jet g=E(P)/P;g[0]=g[0]-2;
        if(j==J)return ((1-2*j)*ED[0]-R(1001)*x/500-V.D[0]*(g[0]+2*f[0])).pos();
        f=f+g;
        Jet U=ED*R(j)+V.D*f;
        P=P+(U+E(U)*R(-1))*inv;
    }
    return false;
}
using Mat=array<array<R,5>,5>;
bool pd(const Mat&M,int from,int to){
    arb_mat_t A,L;
    int n=to-from;
    arb_mat_init(A,n,n);arb_mat_init(L,n,n);
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)
        arb_set(arb_mat_entry(A,i,j),M[i+from][j+from].v);
    for(int i=0;i<n;++i){
        R width;
        for(int j=0;j<n;++j){
            R e;
            auto a=arb_mat_entry(A,i,j);
            arb_get_rad_arb(e.v,a);
            width=width+e;
            arb_get_mid_arb(a,a);
        }
        auto diagonal=arb_mat_entry(A,i,i);
        arb_sub(diagonal,diagonal,width.v,prec);
    }
    bool ok=arb_mat_cho(L,A,prec);
    arb_mat_clear(A);arb_mat_clear(L);
    return ok;
}
int fac(int i){int p=1;for(int j=2;j<=i;++j)p*=j;return p;}
int choose(int n,int k){return fac(n)/fac(k)/fac(n-k);}
struct Node{R x; Mat A,B;};
struct Current{
    int l,u,m,N; bool strong;
    R scale;
    vector<Node> nodes;
    Current(string name,int degree):strong(name=="fl"&&degree==2){
        ifstream f(name+to_string(degree)+".cur");
        int n=0;f>>l>>u>>n>>N>>m;scale=num(f);
        require(l==degree&&u==(l==4?5:l)&&n==4&&m==3&&N==38&&scale.pos(),"header");
        nodes.resize(N+1);
        for(int k=0;k<=N;++k){
            Node& a=nodes[k];a.x=num(f);
            for(int i=0;i<4;++i)for(int j=i;j<4;++j)a.A[i][j]=a.A[j][i]=num(f);
            for(int i=1;i<=4;++i)for(int j=i;j<=4;++j)a.B[i][j]=a.B[j][i]=num(f);
            require(pd(a.B,1,5)&&(k?below(nodes[k-1].x,a.x):arb_is_zero(a.x.v)),"B/knots");
        }
        require(pd(nodes.back().A,0,4),"cone A");
    }
    bool check(const Fields& V,const R& x,bool cone)const{
        R D=V.D[0];
        Mat C,T;
        for(int j=0;j<4;++j){C[j][j]=j;C[j][j+1]=scale;}
        for(int i=0;i<N;++i){
            auto& a=nodes[i];auto& b=nodes[i+1];
            if(below(x,a.x)||below(b.x,x))continue;
            Mat A,B,H;
            R h=b.x-a.x;
            for(int j=0;j<=4;++j)for(int k=0;k<=4;++k){
                R da=(b.A[j][k]-a.A[j][k])/h,db=(b.B[j][k]-a.B[j][k])/h;
                A[j][k]=a.A[j][k]+(x-a.x)*da;
                B[j][k]=a.B[j][k]+(x-a.x)*db;
                H[j][k]=x*(da-D*db)-m*A[j][k]+(m*D-V.D[1]+ (strong?R(801)/200:R(1001)/500)*x)*B[j][k];
            }
            if(cone&&!pd(A,0,4))return false;
            for(int d=l;d<=u;d++){
                T=Mat{};
                Jet P=V.p*R(d*(d+1))+V.q;
                for(int j=1;j<=4;++j){
                    T[j][j]=-j*D;
                    R s=1;
                    for(int k=1;k<=j;++k){
                        T[j][j+1-k]=T[j][j+1-k]+choose(j,k)*fac(k)*V.D[k]/s;
                        s=s*scale;
                        R pk;
                        for(int r=0;r<k;++r)
                            pk=pk+choose(k-1,r)*fac(r)*P[r]*((k-1-r)%2?-1:1)*fac(k-r);
                        T[j][j-k]=T[j][j-k]-choose(j-1,k-1)*pk/s;
                    }
                }
                Mat Z,M;
                for(int j=0;j<=4;++j)for(int k=0;k<=4;++k)
                    for(int r=0;r<=4;++r)Z[j][k]=Z[j][k]+A[j][r]*C[r][k]+B[j][r]*T[r][k];
                for(int j=0;j<=4;++j)for(int k=0;k<=j;++k)M[k][j]=M[j][k]=-H[j][k]-Z[j][k]-Z[k][j];
                if(!pd(M,0,5))return false;
            }
        }
        return true;
    }
};
struct Proof{
    string name;
    vector<Current> low;
    R a,h;
    Poly D,p,q;
    int cells=0,slabs=0;
    bool tail(const Fields& V,const R& x,int i=0,int n=1){
        if(high(V,x,span(R(i),R(i+1))/(42*n),name=="he"?4:3)){++slabs;return true;}
        return n<32&&tail(V,x,2*i,2*n)&&tail(V,x,2*i+1,2*n);
    }
    void cell(int i=0,int n=1){
        R z=span(R(i),R(i+1))/n,x=a+h*z,t=z*32/33,r=x*32/(33*h);
        require(below(t,R(49)/50),"Taylor disk");
        Fields V{D.eval(t,r),p.eval(t,r),q.eval(t,r)};
        bool cone=arb_contains_zero(V.D[0].v);
        bool ok=(!cone||below(V.D[1],R(-1)/5))&&V.p[0].pos();
        if(name=="fl"&&cone)ok=ok&&below(-V.D[1],x)&&below(2*x,-3*V.D[1]);
        if(ok&&name=="he"){
            // Top-order sign for the spin connections c=-1,0,1 at J=8.
            R g=V.p[1]/V.p[0]-2, ab, m;
            arb_abs(ab.v,g.v);
            R m1=-15*g-2*ab-1,m2=10+1000*x;
            arb_min(m.v,m1.v,m2.v,prec);
            for(int c=-1;c<=1;++c){
                R top=(15+4*c)*V.D[1]+(2*c*g-m)*V.D[0]+R(1001)*x/500;
                ok=ok&&below(top,R(-1)/10);
            }
        }
        for(auto& c:low)if(ok)ok=c.check(V,x,cone);
        if(ok&&tail(V,x)){++cells;return;}
        if(n>=1048576){
            arb_printn(x.v,16,0);cout<<" low "<<ok<<endl;
            throw runtime_error("unclosed cell");
        }
        cell(2*i,2*n);cell(2*i+1,2*n);
    }
    Proof(string id):name(id){
        for(int l=2;l<=4;++l)low.emplace_back(id,l);
        ifstream f(".tmp/"+id+".dat");string s;
        vector<pair<R,R>> cover;
        while(getline(f,s)){
            auto k=s.find(' ');a=R(s.substr(0,k),700);h=R(s.substr(k+1),700);
            require(arb_is_exact(a.v)&&arb_is_exact(h.v)&&!arb_contains_zero(h.v),"dyadics");
            D.read(f);p.read(f);q.read(f);
            cover.push_back(h.pos()?make_pair(a,a+h):make_pair(a+h,a));
            cell();
        }
        sort(cover.begin(),cover.end(),[](auto&x,auto&y){return below(x.first,y.first);});
        R end;
        for(auto& seg:cover){
            require(arb_equal(seg.first.v,end.v),"coverage");end=seg.second;
        }
        require(cover.size()==(id=="he"?17:110),"patches");
        for(auto& c:low)require(!below(c.nodes.back().x,end)||id=="fl","last knot");
        // The fluid cone lies strictly before the last patch endpoint.
        if(id=="fl")for(auto& c:low){
            require(below(R(39)/10,c.nodes.back().x)&&below(R(39)/10,end)&&below(a,R(39)/10),"fluid end");
            R t=(R(39)/10-a)*32/(33*h);
            require(below(t,R(49)/50)&&t.pos()&&below(D.eval(t,R(0))[0],0),"fluid cone");
        }
        cout<<id<<" axial ell=2,3,4,5 and [6,infinity) PASS cells="<<cells<<" accepted inverse-L tests="<<slabs<<endl;
        if(id=="he")cout<<"HE polar order 8 principal sign < -1/10 PASS"<<endl;
        else cout<<"fluid homogeneous axial ell=2 Re s >= -1.0025, 2/3 < -Dprime(cone) < 1 PASS"<<endl;
    }
};
int main(){
    try{Proof scalar("he"),fluid("fl");}
    catch(const exception& e){cerr<<e.what()<<endl;return 1;}
    flint_cleanup();
}
