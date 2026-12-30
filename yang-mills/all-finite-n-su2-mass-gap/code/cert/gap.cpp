// Power-sum recurrence and dual arithmetic verification.
#include <fstream>
#include <gmpxx.h>
#include <flint/arb.h>
#include <flint/flint.h>
#include <algorithm>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <map>
#include <vector>
#include <string>
using namespace std;
using Z=mpz_class;
using Q=mpq_class;
static long bits;
void insist(bool ok,const char* s){if(!ok) throw runtime_error(s);}
Q rationalOf(long a,long b){Q q(a,b);q.canonicalize();return q;}
Z floorQ(Q x){Z m;mpz_fdiv_q(m.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());return m;}
struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    Ball(long n):Ball(){arb_set_si(v,n);}
    explicit Ball(const Z& n):Ball(){
        fmpz_t z; fmpz_init(z);fmpz_set_mpz(z,n.get_mpz_t());arb_set_fmpz(v,z);fmpz_clear(z);
    }
    Ball(const Ball& b):Ball(){arb_set(v,b.v);}
    Ball& operator=(const Ball& b){arb_set(v,b.v);return *this;}
    ~Ball(){arb_clear(v);}
};
#define BIN(sym,fn) Ball operator sym(const Ball&a,const Ball&b){Ball c;fn(c.v,a.v,b.v,bits);return c;}
BIN(+,arb_add)
BIN(-,arb_sub)
BIN(*,arb_mul)
BIN(/,arb_div)
Ball ball(const Q& q){return Ball(q.get_num())/Ball(q.get_den());}
Ball magB(const Ball& a){Ball c;arb_abs(c.v,a.v);return c;}
Ball root(const Ball& a,int j){Ball c;arb_root_ui(c.v,a.v,j,bits);return c;}
bool pos(const Ball& a){return arb_is_positive(a.v);}
bool neg(const Ball& a){return arb_is_negative(a.v);}

// At r=2i/5, advance scaled terms. Each omitted triple contracts by <= 1/3.
// Sum of geometric weights = 1/2, sum of k times weights = 3/4.
constexpr int J=432;
void contraction(int m,long t,long i){
    insist(3*4*i*i*(t+400000*i)<25000000L*(J+1)*(J+m-1),"series bound");
}
int shoot(int m,long t,int want){
    int sign=1,total=0;
    for(long i=1;i<=75;i++){
        contraction(m,t,i);
        Ball x=Ball(2*i)/5, A=x*x*x, B=x*x*t/1000000;
        Ball a=0,b=1,c=0,f=1,d=m-1;
        for(int l=2;l<=J;l++){
            Ball h=(A*a-B*b)/(l*(l+m-2));
            f=f+h;d=d+h*(m-1+2*l);a=b;b=c;c=h;
        }
        Ball pad=(magB(a)+magB(b)+magB(c))*(2*(m-1+2*J)+15);
        int s=pos(f-pad)?1:neg(f+pad)?-1:0;
        insist(s!=0,"unresolved sample");
        total+=int(s!=sign);sign=s;
        if(i*400000>t && pos(d*s-pad)){
            insist(total==want,"Arb Sturm");return int(i);
        }
    }
    throw runtime_error("no outgoing sign");
}
// Exact common multiple for the series at r=2i/5. E*4/25=t/6250000,
// (2/5)^3=400000/6250000. Stop at our own outgoing sign.
int shootZ(int m,long t,int want){
    vector<Z> c(J+1),q(J+1);c[0]=1;q[0]=1;
    for(int l=1;l<=J;l++){
        q[l]=6250000L*l*(l+m-2);
        if(l>=2)c[l]=-t*q[l-1]*c[l-2];
        if(l>=3)c[l]+=400000*q[l-1]*q[l-2]*c[l-3];
    }
    Z prod=1;
    for(int l=J;l>=0;l--){c[l]*=prod;prod*=q[l];}
    int sign=1,total=0;
    for(long i=1;i<=75;i++){
        contraction(m,t,i);
        Z f=0,d=0,power;
        mpz_ui_pow_ui(power.get_mpz_t(),i,J-2);
        Z pad=(abs(c[J-2])+i*(abs(c[J-1])+i*abs(c[J])))*power*(2*(m-1+2*J)+15);
        for(int l=J;l>=0;l--){d=d*i+f;f=f*i+c[l];}
        d=2*i*d+(m-1)*f;
        insist(abs(f)>pad,"exact sign");total+=int(sgn(f)!=sign);sign=sgn(f);
        if(i*400000>t && sign*d>pad){insist(total==want,"exact Sturm");return int(i);}
    }
    throw runtime_error("exact end");
}

map<pair<int,int>,long> dataE;
struct Bracket{
    Q l,h;
    Ball a;
    Bracket(Q x):l(x),h(x),a(ball(x)){}
    Bracket(long x):Bracket(Q(x)){}
    Bracket(Q x,Q y,Ball b):l(x),h(y),a(b){insist(x<=y,"bracket");}
};
using I=Bracket;
I operator+(const I&x,const I&y){return {x.l+y.l,x.h+y.h,x.a+y.a};}
I operator-(const I&x,const I&y){return {x.l-y.h,x.h-y.l,x.a-y.a};}
I operator*(const I&x,const I&y){
    insist(x.l>=0,"sign of multiplier");return {y.l*(y.l>=0?x.l:x.h),y.h*(y.h>=0?x.h:x.l),x.a*y.a};
}
I operator/(const I&x,const I&y){
    insist(x.l>=0&&y.l>0,"division");return {x.l/y.h,x.h/y.l,x.a/y.a};
}
I radical(const I&x,int j){
    Z scale=Z(1)<<150;
    auto endpoint=[&](Q a)->Q{
        Z b=floorQ(a*(Z(1)<<(150*j))),e;mpz_root(e.get_mpz_t(),b.get_mpz_t(),j);
        return Q(e)/scale;
    };
    return {endpoint(x.l),endpoint(x.h)+1/Q(scale),root(x.a,j)};
}
I lesser(const I&x,const I&y){
    Ball b; arb_min(b.v,x.a.v,y.a.v,bits);return {min(x.l,y.l),min(x.h,y.h),b};
}
I piBounds(){
    Q term=3,s=0;
    for(long i=0;i<96;i++){
        s+=term;term*=rationalOf((2*i+1)*(2*i+1),8*(i+1)*(2*i+3));
    }
    Ball p;arb_const_pi(p.v,bits);return {s,s+2*term,p};
}
I mu(int m,I c2,I w){
    // R(1)^2=1/pi, R(k+1)^2=k^2/(4 R(k)^2).
    I r=1/piBounds();
    for(long k=1;k<m;k++)r=I(k*k)/(4*r);
    I out=radical(c2*r/w,2);
    Ball a=Ball(m+1)/2,b=Ball(m)/2;
    arb_gamma(a.v,a.v,bits);arb_gamma(b.v,b.v,bits);
    out.a=root(c2.a/w.a,2)*a/b;
    return out;
}
void printCell(I x,Q cut){
    Z k=floorQ(x.l*10000000000L+rationalOf(1,2));
    Q left=Q(k-1)/10000000000L,right=Q(k+1)/10000000000L;
    insist(x.l>cut&&pos(x.a-ball(cut)),"trace floor");
    insist(x.h<right&&pos(x.a-ball(left))&&neg(x.a-ball(right)),"10 digit mismatch");
    cout<<" "<<k;
}
I minimum(initializer_list<I> args){
    auto it=args.begin();I v=*it++;
    for(;it!=args.end();it++)v=lesser(v,*it);
    return v;
}
void trace(int n,int width,int shift,int room){
    int m=max(n,3);
    I w=rationalOf(width,100),c2=n==2?rationalOf(1,4):rationalOf(n-1,8),s=radical(c2/4,3);
    auto e=[&](int h,int j){return s*rationalOf(dataE.at({m+h,j}),1000000);};
    auto trial=[&](int h,int j){
        long z=m+h;
        I factor=j==0?Q(1):j==1?rationalOf(2*z+3,2*z):rationalOf(8*z*z+40*z+33,8*z*(z+2));
        return (z+4*j)*w/8+factor*mu(z,c2,w);
    };
    I g=e(0,0),r=e(0,1),t=e(0,2),o=e(2,0),a=e(4,0),p=e(4,1),b=e(8,0),base=rationalOf(9*n,8);
    I G=trial(0,0),R=trial(0,1),T=trial(0,2),A=trial(4,0);
    I radial=0,angular=0,rest=0;
    if(n<=21){
        I u=e(0,3);
        auto below=[](I x,I y){insist(x.h<y.l&&neg(x.a-y.a),"product ordering");};
        if(n==2){
            I y=minimum({g+u,r+t});
            below(g+t,y);below(2*r,y);
            radial=4*g+3*r+t+y-4*G-3*R-T;
            I v=e(2,1);
            angular=3*o+v+lesser(o+e(2,2),2*v)-3*trial(2,0)-trial(2,1);
            rest=lesser(3*a+p-2*A,2*e(6,0));
        }else{
            I y=minimum({2*g+u,g+r+t,3*r});
            below(2*g+t,y);below(g+2*r,y);
            radial=8*g+3*r+t+y-8*G-3*R-T;
            I z=minimum({2*g+e(4,2),g+r+p,2*r+a,g+t+a});
            below(2*g+p,z);below(g+r+a,z);
            angular=5*g+r+2*a+p+z-5*G-R-2*A-trial(4,1);
            I pair=g+2*a,four=2*g+b;
            if(n==3)pair=pair+lesser(g+a+p,r+2*a)-G-2*A;
            if(n<=6)four=four+lesser(2*g+e(8,1),g+r+b)-2*G-trial(8,0);
            rest=minimum({pair,four,g+a+b,3*a,2*g+e(12,0)});
        }
    }else{
        radial=5*g+r+lesser(2*g+t,g+2*r)-5*G-R;
        angular=2*g+a+lesser(2*g+p,g+r+a)-2*G-A;
        rest=lesser(g+2*a,2*g+b);
    }
    for(auto x:{radial,angular,rest})printCell(x-base,rationalOf(shift+room,1000));
    if(n==2)cout<<" -";
    else printCell(3*o*radical(rationalOf((n+1)*(n+1),(n-1)*(n-1)),3)-base,rationalOf(shift,1000));
}

// Standard normals X, M = X'X. Basis words are products of power sums
// tr(M^a), optionally marked by a traceless M^l. No elementary-symmetric
// differentiation, rank reductions, conditional quadrature or Gram-Schmidt.
using Word=vector<int>;
using Key=pair<Word,int>;
using Poly=map<Key,Z>;
using Mat=vector<vector<Z>>;
using Vec=vector<Z>;
int wt(Word w){return accumulate(w.begin(),w.end(),0);}
Word cat(Word a,Word b){
    a.insert(a.end(),b.begin(),b.end());sort(a.begin(),a.end());return a;
}
struct Wick{
    int n;
    map<Word,Z> known;
    explicit Wick(int n0):n(n0){}
    Z avg(Word w){
        if(w.empty())return 1;
        if(!w[0])return n*avg(Word(w.begin()+1,w.end()));
        auto hit=known.find(w);if(hit!=known.end())return hit->second;
        Word origin=w;
        int a=w.back();w.pop_back();
        // Divergence of X M^(a-1), then differentiate every other trace.
        Z result=(a+2)*avg(cat(w,{a-1}));
        for(int u=0;u<a-1;u++)result+=avg(cat(w,{u,a-1-u}));
        for(size_t i=0;i<w.size();i++){
            int b=w[i];Word v=w;v[i]+=a-1;sort(v.begin(),v.end());
            result+=2*b*avg(v);
        }
        known.emplace(origin,result);return result;
    }
    // One mark is a power of M contracted with a harmonic quadratic.
    // Two marks (10*i+j) indicate the harmonic part of (x'M^i x)(x'M^j x).
    map<pair<Word,pair<int,int>>,Z> pairs;
    Z inner(const Key& x,const Key& y){
        Word w=cat(x.first,y.first);
        int a=x.second,b=y.second;
        if(!a&&!b)return avg(w);
        insist(a>0&&b>0,"mixed rep");
        if(a>b)swap(a,b);
        auto key=make_pair(w,make_pair(a,b));
        if(auto it=pairs.find(key);it!=pairs.end())return it->second;
        auto E=[&](Word p){return avg(cat(w,p));};
        if(a<10)return pairs[key]=n*E({a+b})-E({a,b});
        int i=a/10,j=a%10,k=b/10,l=b%10;
        Z f=E({i+k,j+l})+E({i+l,j+k})+4*E({i+j+k+l});
        Z g=E({i,k,j+l})+E({j,k,i+l})+E({i,l,j+k})+E({j,l,i+k})
            +4*(E({i,j+k+l})+E({j,i+k+l})+E({k,l+i+j})+E({l,k+i+j}))+16*E({i+j+k+l});
        Z h=E({i,j,k,l})+2*E({i+j,k,l})+2*E({i,j,k+l})+4*E({i+j,k+l});
        return pairs[key]=(n+2)*((n+4)*f-g)+2*h;
    }
    Z dot(const Poly& x,const Poly& y){
        Z val=0;
        for(auto&[p,c]:x)for(auto&[q,d]:y)val+=c*d*inner(p,q);
        return val;
    }
    static int marks(int a,int b){return 10*min(a,b)+max(a,b);}
    static int weight(int a){return a/10+a%10;}
    Poly lap(Key key){
        auto [w,l]=key;
        Poly out;
        auto put=[&](Word p,int a,int c){
            sort(p.begin(),p.end());
            while(p.size()&&p[0]==0){p.erase(p.begin());c*=n;}
            out[{p,a}]+=c;
        };
        for(size_t i=0;i<w.size();i++){
            int a=w[i];Word v=w;v.erase(v.begin()+i);
            put(cat(v,{a-1}),l,2*a*(a+2));
            for(int t=0;t<a-1;t++)put(cat(v,{t,a-1-t}),l,2*a);
            for(size_t j=i;j<v.size();j++){
                Word u=v;u[j]+=a-1;put(u,l,8*a*v[j]);
            }
        }
        auto tag=[&](int t,int other){
            if(!t)return;
            auto emit=[&](Word p,int b,int c){if(b>0)put(p,marks(other,b),c);};
            for(size_t i=0;i<w.size();i++){
                Word v=w;v.erase(v.begin()+i);
                emit(v,t+w[i]-1,8*t*w[i]);
            }
            emit(w,t-1,6*t);
            for(int j=0;j<=t-2;j++){
                int c=2*(t-1-j);
                emit(w,t-1,2*c);
                emit(cat(w,{j+1}),t-2-j,c);
                emit(cat(w,{j}),t-1-j,c);
            }
        };
        int a=l/10,b=l%10;
        tag(a,b);tag(b,a);
        for(int i=0;i<a;i++)for(int j=0;j<b;j++){
            int left=a-i+j,right=b-1-j+i;
            if(right)put(w,marks(left,right),8);
        }
        return out;
    }
    Poly act(const Key& key,Q width,Q cutoff,Z common){
        auto z=[&](Q x)->Z{
            x*=common;insist(x.get_den()==1,"nonintegral");return x.get_num();
        };
        auto&[w,l]=key;
        // J = w (degree - Delta + 3N/2 - p1/4) + (p1^2-p2)/(16 d w^2) - cutoff
        Poly out=lap(key);
        for(auto& [idx,x]:out)x*=z(-width);
        out[key]+=z(width*(2*(wt(w)+weight(l))+rationalOf(3*n,2))-cutoff);
        out[{cat(w,{1}),l}]-=z(width/4);
        Z u=z(1/(16*(n-1)*width*width));
        out[{cat(w,{1,1}),l}]+=u;
        out[{cat(w,{2}),l}]-=u;
        return out;
    }
};
// Exact signs by fraction-free leading minors. Check a second elimination
// on Arb balls in the same power-sum basis.
int inertia(Mat& a){
    int m=int(a.size()),count=0;
    vector<vector<Ball>> b(m,vector<Ball>(m));
    for(int i=0;i<m;i++)for(int j=0;j<=i;j++)b[i][j]=Ball(a[i][j]);
    Z last=1;
    for(int i=0;i<m;i++){
        Z pivot=a[i][i];insist(pivot!=0,"minor zero");
        bool minus=sgn(pivot)!=sgn(last);
        insist(minus?neg(b[i][i]):pos(b[i][i]),"ambiguous inertia");
        count+=minus;
        for(int j=i+1;j<m;j++){
            Ball factor=b[j][i]/b[i][i];
            for(int k=i+1;k<=j;k++){
                b[j][k]=b[j][k]-factor*b[k][i];
                Z p=pivot*a[j][k]-a[j][i]*a[k][i];
                insist(mpz_divisible_p(p.get_mpz_t(),last.get_mpz_t()),"division");
                mpz_divexact(a[j][k].get_mpz_t(),p.get_mpz_t(),last.get_mpz_t());
            }
        }
        last=pivot;
    }
    return count;
}
Z denominator(int n,Q width){
    Q u=1/(16*(n-1)*width*width);
    Z a=4*width.get_den(), b=u.get_den(), d=10000;
    mpz_lcm(d.get_mpz_t(),d.get_mpz_t(),a.get_mpz_t());
    mpz_lcm(d.get_mpz_t(),d.get_mpz_t(),b.get_mpz_t());
    return d;
}
struct Trial {int n,w,x,g,d,deg,s,t,u,low,high;};
vector<Poly> basis(int n,int rep,int order){
    vector<int> tags;
    if(rep==0)tags.push_back(0);
    for(int i=1;i<=min(n-1,3);i++){
        if(rep==2)tags.push_back(i);
        if(rep==4)for(int j=i;j<=min(n-1,3);j++)tags.push_back(10*i+j);
    }
    vector<Poly> list;
    for(int h=0;h<=order;h++)for(int l:tags)
    for(int k=0;k<=(n==2?0:h/3);k++)for(int j=0;j<=h/2;j++){
        int i=h-Wick::weight(l)-3*k-2*j;
        if(i<0)continue;
        // All columns times 6^order. Expand U and det by Newton identities.
        Poly p={{{Word(i,1),l},1}};
        for(int z=0;z<order;z++){
            Poly r;
            for(auto&[key,c]:p){
                auto add=[&](Word w,int a){r[{cat(key.first,w),l}]+=a*c;};
                if(z<k){add({1,1,1},1);add({1,2},-3);add({3},2);}
                else if(z<k+j){add({1,1},3);add({2},-3);}
                else add({},6);
            }
            p=std::move(r);
        }
        list.push_back(std::move(p));
    }
    return list;
}
int test(ifstream& in,Wick& W,const Trial& r,int rep,int order){
    if(!order)return 0;
    Q w=rationalOf(r.w,100),cut=rationalOf(9*r.n,8)+rationalOf(r.x,1000);
    Z scale=denominator(r.n,w);
    auto b=basis(r.n,rep,order),low=basis(r.n,rep,r.deg);
    int k=int(low.size()),d=k-int(!rep);
    insist(k==(rep==4?1:rep==2?(r.deg==1?1:r.n==2?2:3):2*r.deg),"low dimension");
    auto read=[&](){
        Poly f;
        for(auto& el:b){
            Z a;insist(bool(in>>a),"truncated witness");
            if(a!=0)for(auto&[key,c]:el)f[key]+=a*c;
        }
        Poly h;
        for(auto&[key,c]:f)if(c!=0)
            for(auto&[idx,z]:W.act(key,w,cut,scale))h[idx]+=c*z;
        return make_pair(f,h);
    };
    Mat R(k+d,Vec(k+d));
    for(int i=0;i<k;i++)for(int j=0;j<=i;j++)R[i][j]=W.dot(low[i],low[j]);
    vector<Poly> F,H;
    for(int i=0;i<d;i++){
        auto [f,h]=read();
        for(int j=0;j<k;j++)R[k+i][j]=W.dot(h,low[j]);
        F.push_back(f);H.push_back(h);
        for(int j=0;j<=i;j++){
            Z c=W.dot(h,F[j]);
            insist(c==W.dot(f,H[j]),"self adjoint");
            R[k+i][k+j]=W.dot(h,H[j])-(scale/1000)*r.d*c;
        }
    }
    Mat gram(R.begin(),R.begin()+k);
    insist(inertia(gram)==0&&inertia(R)==d,"projected form");
    auto sign=[&](Z c){
        Mat M(1,Vec(1,c));
        insist(inertia(M)==1,"one-dimensional sign");
    };
    if(!rep){
        auto [f,h]=read();
        sign(W.dot(f,h)+(scale/1000)*(r.x+r.g)*W.dot(f,f));
        if(r.low){
            auto [v,y]=read();
            sign(W.dot(y,y)+(scale/10000)*(10*r.x+r.low)*W.dot(v,y));
        }
    }else if(rep==2&&r.high){
        auto [f,h]=read();
        sign(W.dot(f,h)+(scale/10000)*(10*r.x-r.high)*W.dot(f,f));
    }
    return d;
}
void moments(int n){
    Wick W(n);Q z=rationalOf(1,n-1),base=rationalOf(9*n,8);
    Z scale=denominator(n,1);
    auto apply=[&](const Poly&p,Q cut){
        Poly out;
        for(auto&[k,v]:p)for(auto&[idx,c]:W.act(k,1,cut,scale))out[idx]+=v*c;
        return out;
    };
    for(int rep=0;rep<3;rep++){
        Poly p;Q mu=0;
        if(rep==0)p[{{},0}]=1;
        if(rep==1){p[{{1},0}]=1;p[{{},0}]=-3*n;mu=rationalOf(5,2);}
        if(rep==2){p[{{},1}]=1;mu=2-z/2;}
        Poly f=apply(p,base+mu),g=apply(f,base+mu);
        insist(W.dot(f,p)==0,"mean");
        Q den=Q(W.dot(p,p))*scale*scale;
        Q a=Q(W.dot(f,f))/den,b=Q(W.dot(f,g))/den/scale,c=Q(W.dot(g,g))/den/scale/scale;
        insist(W.dot(f,f)==W.dot(p,g),"square");
        if(rep>0){
            Poly third=apply(g,base+mu);
            Q fifth=Q(W.dot(g,third))/den/scale/scale/scale;
            Q sixth=Q(W.dot(third,third))/den/scale/scale/scale/scale;
            insist(W.dot(f,third)==W.dot(g,g),"fourth");
            if(rep==1){
                insist(1024*fifth==72155+z*(1404530+z*(5954223+z*(6772404-280980*z))),"scalar fifth");
                insist(32768*sixth==15234323+z*(439840089+z*(2858767941L+z*(6559849323L+
                    z*(4213017900L-1301832000*z)))),"scalar sixth");
            }else{
                insist(1024*fifth==27795+z*(487426+z*(2023187+z*(1070940+z*(-2227160+696992*z)))),"tensor fifth");
                insist(32768*sixth==5151051+z*(132379929+z*(867668629+z*(1653296075+
                    z*(-381261084+z*(-1713041440+970238720*z))))),"tensor sixth");
            }
        }
        if(rep==0){
            insist(32*a==9*(1+z)&&b==a*(4+rationalOf(1,6)+2*z),"Wick");
        }else if(rep==1){
            insist(32*a==17+129*z&&64*b==155+z*(1275+1044*z)&&
                1024*c==12639+z*(159966+z*(389907+79380*z)),"scalar");
        }else{
            insist(32*a==9+z*(81-40*z)&&64*b==75+z*(675+z*(232-292*z))&&
                1024*c==5487+z*(65870+z*(139651-z*(84700+768*z))),"tensor");
        }
    }
}
int main(int argc,char**argv){
    try{
        insist(argc==2,"bits");bits=stoi(argv[1]);insist(bits==256||bits==512,"precision");
        flint_set_num_threads(1);
        cout<<"Arb "<<bits<<"\nFLINT "<<flint_version<<endl;
        int m,j;long u;
        for(int i=0;i<205;i++){
            insist(bool(cin>>m>>j>>u)&&m>=3&&j>=0&&j<=3&&m<=(j==3?21:68-4*j)&&u>0&&u<21000000,"trial");
            insist(dataE.emplace(make_pair(m,j),u).second,"duplicate");
            cout<<"node "<<m<<" "<<j<<" "<<u;
            for(int plus=0;plus<=1;plus++){
                int end=shoot(m,u+1000*plus,j+plus);
                insist(end==shootZ(m,u+1000*plus,j+plus),"end");
                cout<<" "<<j+plus<<" "<<end;
            }
            cout<<'\n';
        }
        insist(bool(cin>>m>>j>>u)&&!m&&!j&&!u,"separator");
        for(int n=3;n<=26;n++)moments(n);
        cout<<"moments 3 through 26 to degree six"<<endl;
        ifstream file("witnesses");
        for(int n=2;n<=60;n++){
            Trial r;
            insist(bool(cin>>r.n>>r.w>>r.x>>r.g>>r.d>>r.deg>>r.s>>r.t>>r.u>>r.low>>r.high),"parse");
            insist(r.n==n&&r.w>0&&r.w<=100&&r.x>0&&r.x<2000&&r.g>0&&r.g<200&&r.x+r.g>=1100,"coefficients");
            insist(r.d>0&&r.d<500&&r.deg==1+(n<=21)&&r.s>=2&&r.s<=16&&r.t>=2&&r.t<=16,"row");
            insist(n<=6?(r.u>=2&&r.u<=16):r.u==0,"four");
            insist(n<=10?(r.low>10*r.g&&r.low<2000&&r.high>10*r.x&&r.high<20000):(!r.low&&!r.high),"upper");
            Wick W(n);
            cout<<"row "<<n<<" "<<r.x+r.g;
            trace(n,r.w,r.x,r.d);
            int a=test(file,W,r,0,r.s),b=test(file,W,r,2,r.t),c=test(file,W,r,4,r.u);
            cout<<" "<<a<<" "<<b<<" "<<c<<" 1 "<<r.low<<" "<<r.high<<endl;
        }
        string junk;
        insist(!(cin>>junk)&&cin.eof()&&!(file>>junk)&&file.eof(),"trailing");
        cout<<"gap PASS"<<endl;
        flint_cleanup_master();return 0;
    } catch(const exception& e){cerr<<"failed: "<<e.what()<<endl;return 1;}
}
