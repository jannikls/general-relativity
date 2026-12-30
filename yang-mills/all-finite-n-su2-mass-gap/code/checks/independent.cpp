// Independent check. Three samples per unit, unreduced labelled product
// lists, Laguerre integration by polynomial coefficients, interval determinants.
#include <gmpxx.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/flint.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Z=mpz_class;
using Q=mpq_class;
#define require(b) do{if(!(b)){cout.flush();cerr<<"failed at "<<__LINE__<<": "<<#b<<endl;throw runtime_error("audit check failed");}}while(false)
Q rat(long a,long b){Q q(a,b);q.canonicalize();return q;}
int bits;
struct B {
    arb_t t;
    B(){arb_init(t);}
    B(long x):B(){arb_set_si(t,x);}
    explicit B(const Z& x):B(){
        fmpz_t z; fmpz_init(z);fmpz_set_mpz(z,x.get_mpz_t());
        arb_set_fmpz(t,z);fmpz_clear(z);
    }
    B(const B& u):B(){arb_set(t,u.t);}
    B& operator=(const B& u){arb_set(t,u.t);return *this;}
    ~B(){arb_clear(t);}
};
B operator+(const B& a,const B& b){B x;arb_add(x.t,a.t,b.t,bits);return x;}
B operator-(const B& a,const B& b){B x;arb_sub(x.t,a.t,b.t,bits);return x;}
B operator*(const B& a,const B& b){B x;arb_mul(x.t,a.t,b.t,bits);return x;}
B operator/(const B& a,const B& b){B x;arb_div(x.t,a.t,b.t,bits);return x;}
B cv(Q a){return B(a.get_num())/B(a.get_den());}
B root(B a,int k){B b;arb_root_ui(b.t,a.t,k,bits);return b;}
B absval(B a){arb_abs(a.t,a.t);return a;}
bool positive(const B& x){return arb_is_positive(x.t);}

void shoot(int m,long u,int target){
    require(m>=3 && u>0 && u<21000000);
    // Compute at i/3 by ordinary series coefficients and derivative,
    // compared to exact scaled terms generated anew at every sample.
    constexpr int J=400;
    vector<B> a(J+1);
    a[0]=1;
    B E=B(u)/1000000;
    for(int k=2;k<=J;k++)a[k]=((k>=3?a[k-3]:B(0))-E*a[k-2])/(k*(k+m-2));
    int sign=1,count=0;
    for(long i=1;i<=80;i++){
        long y=3*u*i*i,z=1000000*i*i*i;
        require(4*(y+z)<27000000L*(J+1)*(J+m-1));
        B x=B(i)/3,f=0,d=0,h=1;
        Z v=1,w=m-1,t0=0,t1=0,t2=1;
        B tail=0;
        for(int k=0;k<=J;k++){
            if(k){
                long div=27000000L*k*(k+m-2);
                Z num=z*t0-y*t1;
                v=v*div+num;
                w=w*div+(m-1+2*k)*num;
                t0=t1*div;t1=t2*div;t2=num;
            }
            B term=h*a[k];
            f=f+term;d=d+(m-1+2*k)*term;
            if(k>=J-2)tail=tail+absval(term);
            h=h*x;
        }
        // rho=4: 3 sum (a+6j)/4^j = a+8
        Z err=(abs(t0)+abs(t1)+abs(t2))*(m-1+2*J+8);
        B pad=tail*(m-1+2*J+8);
        require(abs(v)>err && positive(sgn(v)*f-pad));
        if(sign!=sgn(v)){count++;sign=-sign;}
        if(i*1000000>3*u && w*sign>err){
            require(positive(sign*d-pad) && positive(x-E) && count==target);
            cout<<' '<<count<<' '<<i;
            return;
        }
    }
    throw runtime_error("outgoing test");
}

Q dyadic(Q a,int k,int dir){
    Z scale=Z(1)<<128;
    Z v=(a.get_num()<<(k*128))/a.get_den(),z;
    int exact=mpz_root(z.get_mpz_t(),v.get_mpz_t(),k);
    if(dir && (!exact || Q(v)*a.get_den()!=Q(a.get_num()<<(k*128))))z+=1;
    return Q(z)/scale;
}
Q atanBound(int b,int high){
    Q s=0,p=rat(1,b);
    for(int i=0;i<80+high;i++){s+=p/(2*i+1);p/=-b*b;}
    return s;
}
Q pi[2];
struct Value{Q lo,hi;B ball;};
Value exact(Q q){return {q,q,cv(q)};}
Value operator+(const Value&a,const Value&b){return {a.lo+b.lo,a.hi+b.hi,a.ball+b.ball};}
Value operator-(const Value&a,const Value&b){return {a.lo-b.hi,a.hi-b.lo,a.ball-b.ball};}
Value times(const Value&a,Q f){require(f>=0);return {a.lo*f,a.hi*f,a.ball*cv(f)};}
Value cube(Q a){return {dyadic(a,3,0),dyadic(a,3,1),root(cv(a),3)};}
Value least(vector<Value> l){
    Value z=l.at(0);
    for(auto& b:l){
        z.lo=min(z.lo,b.lo);z.hi=min(z.hi,b.hi);
        arb_min(z.ball.t,z.ball.t,b.ball.t,bits);
    }
    return z;
}
Q lag(int m,int j){
    Q a=rat(m,2);
    vector<Q> l={1};
    if(j==1)l={a,-1};
    if(j==2)l={a*(a+1),-2*(a+1),1};
    require(j<=2);
    auto integrate=[&](Q v){
        Q s=0;
        for(unsigned i=0;i<l.size();i++)for(unsigned k=0;k<l.size();k++){
            Q term=l[i]*l[k];
            for(unsigned r=0;r<i+k;r++)term*=v+r;
            s+=term;
        }
        return s;
    };
    return integrate(a+rat(1,2))/integrate(a);
}
Value trial(int m,int j,Q w,Q c2){
    // Shift by 2 from the independent even and odd base cases.
    Q f=1;
    for(int k=m;k>=3;k-=2)f*=rat(k-1,k-2);
    Q q=f*f*c2/w;
    auto bound=[&](int side)->Q{
        Q y;
        if(m%2)y=q/pi[1-side];else y=q*pi[side]/4;
        return dyadic(y,2,side);
    };
    B a=B(m)/2,b=B(m+1)/2,c,d;
    arb_gamma(c.t,b.t,bits);arb_gamma(d.t,a.t,bits);
    Value mu{bound(0),bound(1),root(cv(c2/w),2)*c/d};
    return exact(w*(m+4*j)/8)+times(mu,lag(m,j));
}
map<pair<int,int>,long> levels;
struct Compare{
    int n,m;
    Q w,c2;
    Value scale;
    map<pair<int,int>,Value> cache;
    Compare(int N,int width):n(N),m(max(3,N)),w(rat(width,100)),
        c2(n==2?rat(1,4):rat(n-1,8)),scale(cube(c2/4)){}
    // Each pattern gives an independent product block.  A negative symmetry
    // uses strictly increasing indices. Top shells reach the first omission.
    Value block(vector<int> ell,int shell,int symmetry=1){
        vector<long> energies;
        Value removed=exact(0);
        int tests=0;
        int limit=shell+1;
        int count=ell.size()==2?(limit+1)*(limit+1):(limit+1)*(limit+1)*(limit+1);
        for(int id=0;id<count;id++){
            int t=id,sum=0,prior=-1;
            vector<pair<int,int>> keys;
            bool ok=true;
            for(size_t a=0;a<ell.size();a++){
                int j=t%(limit+1);t/=limit+1;
                if(a && ell[a-1]==ell[a] && (j<prior || (symmetry<0&&j==prior)))ok=false;
                prior=j;sum+=j;
                keys.emplace_back(m+2*ell[a],j);
            }
            if(!ok||sum>limit)continue;
            long val=0;
            for(auto key:keys){
                val+=levels.at(key);
                if(sum<=shell){
                    if(!cache.count(key))cache[key]=trial(key.first,key.second,w,c2);
                    removed=removed+cache.at(key);
                }
            }
            if(sum<=shell)tests++;
            energies.push_back(val);
        }
        sort(energies.begin(),energies.end());
        require(int(energies.size())>tests);
        // Higher sums dominate a boundary configuration by lowering indices.
        for(int h:ell)for(int j=1;j<=limit;j++)
            require(levels.at({m+2*h,j})>levels.at({m+2*h,j-1}));
        long total=accumulate(energies.begin(),energies.begin()+tests+1,0L);
        return times(scale,rat(total,1000000))-removed;
    }
    vector<Value> get(){
        if(n==2){
            auto r=block({0,0},2),a=block({1,1},1),b=block({2,2},0);
            require(positive(block({0,0},2,-1).ball-r.ball));
            require(positive(block({1,1},1,-1).ball-a.ball));
            return {r,a,least({b,block({3,3},-1)})};
        }
        int q=n<=21?2:1;
        auto rad=block({0,0,0},q),ang=block({2,0,0},q-1);
        vector<Value> rest{block({2,2,0},n==3?0:-1),block({4,0,0},n<=6?0:-1)};
        if(n<=21){
            rest.push_back(block({4,2,0},-1));rest.push_back(block({2,2,2},-1));rest.push_back(block({6,0,0},-1));
        }
        // Compute shifted scale directly by cubing the entire prefactor.
        Value shift=times(cube(rat((n+1)*(n+1),32*(n-1))),rat(3*levels.at({n+2,0}),1000000));
        return {rad,ang,least(rest),shift};
    }
};
constexpr long unit=100000000000000L;
Z decimal(Value a,Q cut){
    Q v=a.lo*unit+rat(1,2);
    Z y;mpz_fdiv_q(y.get_mpz_t(),v.get_num_mpz_t(),v.get_den_mpz_t());
    Q low=Q(y-1)/unit,high=Q(y+1)/unit;
    require(a.lo>cut && low>cut && a.hi<high && positive(a.ball-cv(low)) && positive(cv(high)-a.ball));
    return y;
}
void determinants(const char* path,int expected){
    ifstream in(path);
    int n,k,count=0,tests=0;
    while(in>>n>>k){
        require(1<=n&&n<=7 && 0<=k && k<n);
        vector<B> a;
        vector<long> shift(n);
        for(int j=0;j<n*n;j++){
            Z x;require(bool(in>>x));a.emplace_back(x);
            if(j%(n+1)==0)shift[j/(n+1)]=-long(mpz_sizeinbase(x.get_mpz_t(),2)/2);
        }
        // Keep huge witness coordinates from dominating pivot selection.
        // Each leading determinant changes by a strictly positive square.
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            arb_mul_2exp_si(a[i*n+j].t,a[i*n+j].t,shift[i]+shift[j]);
        for(int p=1;p<=n;p++){
            arb_mat_t g;arb_mat_init(g,p,p);
            for(int i=0;i<p;i++)for(int j=0;j<p;j++)arb_set(arb_mat_entry(g,i,j),a[i*n+j].t);
            B val;arb_mat_det(val.t,g,bits);arb_mat_clear(g);
            require(positive((p<=k || (p-k)%2==0?1:-1)*val));
            tests++;
        }
        count++;
    }
    require(in.eof() && count==expected);
    cout<<"determinants "<<count<<" "<<tests<<"\n";
}

void infinite_tail(){
    ifstream in("moments");
    vector<vector<vector<B>>> coeff(2,vector<vector<B>>(7));
    for(auto& row:coeff){
        row[0]={1}; row[1]={0};
        for(int j=2;j<=6;j++){
            long d,k,m,x;
            require(bool(in>>d>>k>>m)&&j==k&&m<=j+1);
            while(m--){require(bool(in>>x));row[j].push_back(B(x)/d);}
        }
    }
    // Rationalize (y-1)/z. No singular interval at z=0.
    auto cell=[&](B z,bool seam){
        auto lev=[&](int h,int j){
            B t=2*h-2+h*(h-2)*z;
            B y=root(1+t*z,3);
            return 3*t/(8*(y*y+y+1))+(2*j+1)*root(3,2)/(4*root(y,2))
                -(B(11)/400+B(5*j*(j+1))/12)*z/(y*y);
        };
        B g=lev(0,0),r=lev(0,1),t=lev(0,2),a=lev(4,0),p=lev(4,1),b=lev(8,0);
        B radial=5*(g-B(190)/1000)+r-B(1065)/1000,angular=2*(g-B(190)/1000)+a-B(1190)/1000;
        for(auto f:{2*g+t+radial,g+2*r+radial,2*g+p+angular,g+a+r+angular,
                    2*g+b,g+2*a})require(positive(f-B(9)/8-B(1052)/1000));
        require(positive(g-B(182)/1000));
        require(positive(9*(1+z)/32-B(66)/1000*(B(25)/6+2*z+B(66)/1000)));
        for(int rep=0;rep<2;rep++){
            vector<B> m;
            for(auto& c:coeff[rep]){
                B y=0;
                for(auto it=c.rbegin();it!=c.rend();it++)y=y*z+*it;
                m.push_back(y);
            }
            B x=(rep?2-z/2:B(5)/2)-B(1034)/1000;
            B u=B(rep?290:242)/1000,v=B(rep?21:15)/1000;
            vector<B> V{1,0-u,v},J{x,1-u*x,v*x-u,v};
            auto inner=[&](vector<B> l,vector<B> r){
                B y=0;
                for(size_t i=0;i<l.size();i++)for(size_t j=0;j<r.size();j++)y=y+l[i]*r[j]*m[i+j];
                return y;
            };
            B q=inner({1},J);
            B margin=B(15)/1000*inner(V,J)-inner(J,J)+q*q;
            require(positive(margin-B(8)/1000));
            if(seam)cout<<"seam "<<rep<<" margin>0.008"<<endl;
        }
    };
    constexpr int pieces=512;
    for(int k=0;k<pieces;k++){
        B x=B(k)/(60*pieces),y=B(k+1)/(60*pieces),z;
        arb_union(z.t,x.t,y.t,bits);
        cell(z,false);
    }
    cell(B(1)/60,true);
    cout<<"tail cells "<<pieces<<endl;
}
int main(int argc,char** argv){
    require(argc==2);bits=stoi(argv[1]);require(bits==256||bits==512);
    flint_set_num_threads(1);
    cout<<flint_version<<" "<<bits<<endl;
    infinite_tail();
    ifstream in("trials");
    int m,j;long u;
    for(int i=0;i<205;i++){
        require(bool(in>>m>>j>>u));
        require(levels.emplace(make_pair(m,j),u).second);
        cout<<"sturm "<<m<<" "<<j<<" "<<u;
        shoot(m,u,j);shoot(m,u+1000,j+1);cout<<'\n';
    }
    require(bool(in>>m>>j>>u) && !(m||j||u));
    for(int i=0;i<=1;i++)pi[i]=4*(atanBound(2,i)+atanBound(3,i));
    for(int n=2;n<=60;n++){
        int id,w,x,h,d,q,s,t,v,l,b;
        require(bool(in>>id>>w>>x>>h>>d>>q>>s>>t>>v>>l>>b) && n==id);
        require(x+h==(n==2?1139:n<=28?1100:n<=39?1112:1121));
        Compare c(n,w);
        auto floors=c.get();
        cout<<"trace "<<n<<" "<<x+h;
        for(unsigned i=0;i<floors.size();i++){
            auto a=floors[i]-exact(rat(9*n,8));
            cout<<" "<<decimal(a,rat(x+(i==3?0:d),1000));
        }
        cout<<endl;
        if(n==2){
            for(auto& f:floors)require(f.lo>rat(35157,10000)&&positive(f.ball-cv(rat(35157,10000))));
        }
        if(n==5){
            auto a=floors[2]-exact(rat(9*n,8)+rat(x+d,1000));
            require(a.lo==a.hi && a.lo==rat(983,2000000) && positive(cv(rat(1,1000))-a.ball));
            cout<<"exact N5 room left "<<a.lo<<endl;
        }
        if(n==3){
            Compare old(3,76);
            Value v=least({old.block({0,0,0},1),old.block({2,0,0},0),
                          old.block({2,2,0},-1),old.block({4,0,0},-1)});
            cout<<"basic N3 "<<decimal(v-exact(rat(27,8)),0)<<endl;
        }
        if(n>2){
            auto unshifted=times(c.scale,rat(3*levels.at({n+2,0}),1000000));
            require(positive(cv(rat(9*n,8)+rat(x,1000))-unshifted.ball));
        }
    }
    determinants("matrices",200);
    determinants("disk",6);
    flint_cleanup_master();
}
