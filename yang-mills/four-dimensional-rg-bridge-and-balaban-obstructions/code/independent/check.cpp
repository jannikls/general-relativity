// Independent implementation with backward Bessel recurrence.
#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <map>
#include <vector>
#include <string>
#include <fstream>
#include <iostream>
#include <stdexcept>
using namespace std;
int prec;
#define MUST(x) do{if(!(x))throw runtime_error(string(#x)+" line "+to_string(__LINE__));}while(0)
struct R {
    arb_t v;
    R(long i=0){arb_init(v);arb_set_si(v,i);}
    R(const R& z){arb_init(v);arb_set(v,z.v);}
    R(R&& z) noexcept{arb_init(v);arb_swap(v,z.v);}
    ~R(){arb_clear(v);}
    R& operator=(R z){arb_swap(v,z.v);return *this;}
    R& operator+=(const R& z){arb_add(v,v,z.v,prec);return *this;}
};
#define BINARY(op,f) R operator op(const R& x,const R& y){R z;f(z.v,x.v,y.v,prec);return z;}
BINARY(+,arb_add) BINARY(-,arb_sub) BINARY(*,arb_mul) BINARY(/,arb_div)
bool operator<(const R& x,const R& y){return arb_lt(x.v,y.v);}
#define FUNC(g,f) R g(const R& x){R z;f(z.v,x.v,prec);return z;}
FUNC(root,arb_sqrt) FUNC(ln,arb_log) FUNC(ex,arb_exp) FUNC(cosp,arb_cos_pi)
FUNC(sinp,arb_sin_pi) FUNC(th,arb_tanh) FUNC(ash,arb_asinh) FUNC(ath,arb_atanh)
R sq(const R& x){return x*x;}
R pow4(const R& x){return sq(sq(x));}
R pi(){R x;arb_const_pi(x.v,prec);return x;}
R cap(const R& x){R z;arb_get_ubound_arf(arb_midref(z.v),x.v,prec);return z;}
R wide(R x,const R& y){arb_add_error(x.v,y.v);return x;}
R dec(const char *s){R x;MUST(!arb_set_str(x.v,s,prec));return x;}
string show(const R& x,int d=46){
    MUST(arb_is_finite(x.v));
    char* buf=arb_get_str(x.v,d,ARB_STR_NO_RADIUS);
    string s(buf);flint_free(buf);
    R a=dec(s.c_str()),dif=x-a,eps=dec(("1e-"+to_string(d-1)).c_str());
    arb_abs(a.v,a.v);arb_abs(dif.v,dif.v);
    MUST(dif<a*eps);
    return s;
}
using Vec=vector<R>;
// One-dimensional spectra folded only by reflection. Enumerate ordered
// pairs of pairs. Take the log only after multiplication of all factors.
R det4(int L,int half){
    struct Pair {R x;int mult;};
    auto pairs=[&](int a,int b){
        vector<Pair> p;
        for(int i=a;i<=L;i+=2)for(int j=b;j<=L;j+=2){
            if(a==b && i>j)continue;
            int w=(i && i<L?2:1)*(j && j<L?2:1)*(a==b && i!=j?2:1);
            p.push_back({4-2*(cosp(R(i)/L)+cosp(R(j)/L)),w});
        }
        return p;
    };
    auto u=pairs(half>=1,half>=2), v=pairs(0,0);
    map<int,R> buckets;
    int count=0;
    for(const auto& a:u)for(const auto& b:v){
        R z=a.x+b.x;
        if(!half && arb_is_zero(z.v))continue;
        MUST(0<z);
        int w=a.mult*b.mult;
        R& prod=buckets.try_emplace(w,1).first->second;
        arb_mul(prod.v,prod.v,z.v,prec);
        count+=w;
    }
    MUST(count==L*L*L*L-(!half));
    R logD;
    for(auto& [w,vv]:buckets)logD+=w*ln(vv);
    return logD;
}
void determinants(){
    Vec g(65);
    for(int n=2;n<=64;n++){
        g[n]=32*root(2*pi())*ex(3*det4(n,0)-2*det4(n,1)-det4(n,2))/(pow4(n)*sq(n));
        cout<<"G "<<n<<" "<<show(g[n])<<"\n";
        if(n%2==0 && n>=4){
            R gap=sq(n/2)*ln(g[n]/g[n/2]);MUST(R(1)/65<gap);
            cout<<"doubling "<<n/2<<" "<<show(gap)<<"\n";
        }
    }
    // Count points of doubled Euclidean radius < 60 in each grid.
    map<int,int> mult;
    for(int i=-59;i<=59;i++)for(int j=-58;j<=58;j+=2)for(int k=-58;k<=58;k+=2){
        int r=i*i+j*j+k*k;
        if(r && r<3600)mult[r]+=i%2?1:3;
    }
    R logfactor;
    for(auto [r,w]:mult)logfactor+=(-4*w)*ath(ex((0-pi())*root(r)));
    R tail=R(40)*63*63*63*ex(-60*pi());
    MUST(tail<dec("1e-74") && 8*ex(-2*pi())<R(1)/2);
    cout<<"G inf "<<show(root(pi()/2)*ex(wide(logfactor,tail)))<<"\n";
    R cost=1024000000*ex(-25),ratio=pow4(R(11)/10)*11/10*ex(R(-5)/2);
    MUST(cost<R(1)/65 && ratio<1 && R(5)/2<4*ash(root(R(1)/2)) && ex(pi())<32);
    cout<<"budget "<<show(cost)<<" "<<show(ratio)<<" "<<show(tail)<<"\n";
    for(int n:{8,12,16,24,32}){
        R a=R(32)/23;
        cout<<"signed "<<n<<" "<<show(a*root(a)*g[n/2]-g[n])<<"\n";
    }
    for(int n:{2,3,4,8,16,32,64}){
        R V=pow4(n),z=cosp(1/(4*sq(n)));
        R costgap=V*(16*(1-z)-(1-cosp(1/sq(n))));
        R low=((16*V-1)*(1-z)+(7*V-1)*ln(z))/4;
        R high=(1-10*V)*ln(z)/4;
        MUST(0<costgap && 0<low && low<high);
        cout<<"circle "<<n<<" "<<show(costgap)<<" "<<show(low)<<" "<<show(high)<<"\n";
    }
}
// I_{n+1}/I_n in [0,x/(2n+2)] at depth H, backwards recurrence.
Vec wilson(int su,R x,int K){
    int H=K+su+110;
    R next=wide(0,x/(2*H+2));
    Vec c(K+1);c[0]=1;
    for(int i=H-1;i>=su;i--){
        next=x/(2*(i+1)+x*next);
        if(i<K+su)c[i-su+1]=next;
    }
    for(int i=2;i<=K;i++)c[i]=c[i]*c[i-1];
    return c;
}
R mean(int su,R x){return wilson(su,x,1)[1];}
template<class F> R bisect(F fun,R a,R b){
    MUST(fun(a)<0 && 0<fun(b));
    for(int i=0;i<206;i++){
        R m=(a+b)/2,y=fun(m);
        if(y<0)a=m;
        else {MUST(0<y);b=m;}
    }
    R c;arb_union(c.v,a.v,b.v,prec);return c;
}
void thresholds(){
    R b=bisect([](R x){return 11*ln(x)-(1-1/sq(x))*sq(pi());},R(3)/2,2);
    cout<<"drift "<<show(b)<<" "<<show(11*ln(2)/(3*sq(pi())))<<"\n";
    R su=ath(R(1)/5),u=bisect([](R x){return 5*mean(0,x)-1;},R(1)/4,1);
    R equiv=bisect([](R x){return 5*mean(1,x)-1;},R(1)/2,1);
    MUST(5*th(dec(".20273255"))<1 && 1<5*th(dec(".20273256")));
    MUST(5*mean(0,dec(".40827722"))<1 && 1<5*mean(0,dec(".40827723")));
    MUST(5*mean(1,dec(".8"))<1 && 1<5*mean(1,dec(".8232")));
    cout<<"window "<<show(su)<<" "<<show(u)<<" "<<show(equiv)<<"\n";
}
// Positive range sums in a binary tree for each parity. No subtraction
// of near-equal Laurent coefficients or differences of tail estimates.
Vec product(int su,const Vec& v){
    int n=int(v.size())-1,p=1;
    while(p<=n)p*=2;
    Vec tree(4*p),z(2*n+1);
    for(int i=0;i<=n;i++)for(int j=0;j<=i;j++){
        R y=v[i]*v[j];
        if(i!=j)arb_mul_2exp_si(y.v,y.v,1);
        if(!su){
            z[i+j]+=y;
            if(j){z[i-j]+=y;if(i==j)z[0]+=y;}
        }else{
            int lo=p+(i-j)/2,hi=p+(i+j)/2,base=((i+j)&1)*2*p;
            while(lo<=hi){
                if(lo&1)tree[base+lo++]+=y;
                if(!(hi&1))tree[base+hi--]+=y;
                lo/=2;hi/=2;
            }
        }
    }
    if(su){
        for(int s:{0,2*p})for(int i=2;i<2*p;i++)tree[s+i]+=tree[s+i/2];
        for(int i=0;i<=2*n;i++)z[i]=tree[(i&1)*2*p+p+i/2];
    }
    return z;
}
int dim(int g,int j){return 1+g*j;}
int weight(int g,int j){return g?1+j:1+(j>0);}
struct Orbit {
    int g,K;
    Vec c;
    R tail;
    Orbit(int group,R b,int cut,bool skip):g(group),K(cut),c(wilson(g,skip?4*b:b,K+1)){
        if(skip)for(R& x:c)x=pow4(x);
        R ratio=(skip?4*b:b)/(2*(K+g+2));
        if(skip)ratio=pow4(ratio);
        ratio=ratio*sq(R(K+3)/(K+2));
        MUST(ratio<R(1)/2);
        tail=cap(2*weight(g,K+1)*dim(g,K+1)*c.back());
        c.pop_back();
    }
    void step(){
        Vec h=c;
        R mass;
        for(int n=0;n<=K;n++){
            h[n]=h[n]*dim(g,n);
            mass+=weight(g,n)*h[n];
        }
        Vec a=product(g,product(g,h));
        R S=cap(mass)+tail;
        R err=cap(4*tail*S*sq(S)),d=wide(a[0],err),u;
        MUST(0<d);
        for(int n=K+1;n<=4*K;n++)u+=weight(g,n)*a[n];
        tail=cap(pow4((cap(u)+err)/d));
        for(int n=1;n<=K;n++){
            R raw=wide(a[n],err/weight(g,n));
            c[n]=pow4(raw/(d*dim(g,n)));
        }
    }
};
void grid(){
    for(int g:{1,0})for(int z=5;z<=205;z+=5){
        int t=z==205?23:z;
        R beta=R(t)/10;
        Orbit o(g,beta,132,false);
        R prev;
        for(int k=0;k<=10;k++){
            MUST(o.tail<dec("1e-50")*o.c[1]);
            R now=R(-1-2*g)/(2*ln(o.c[1]));
            cout<<"grid "<<(g?"S":"A")<<" "<<t<<" "<<k;
            for(int j=1;j<=3;j++)cout<<" "<<show(o.c[j]);
            if(k)cout<<" "<<show(now-prev);
            cout<<"\n";prev=now;
            if(k==1)MUST(arb_overlaps(o.c[1].v,pow4(mean(g,4*beta)).v));
            if(k!=10)o.step();
        }
    }
}
void bridge(){
    constexpr int K=220;
    Vec target=wilson(1,dec(".8232"),K);
    for(int z:{23,30,40,60})for(int g:{1,0}){
        R b=R(z)/10,m=mean(1,b);
        if(!g)b=bisect([&](R t){return mean(0,t)-m;},R(1)/2,4);
        cout<<"input "<<g<<" "<<z<<" "<<show(b)<<"\n";
        Orbit o(g,b,K,true);
        int first=0,local=0;
        for(int k=1;k<=24;k++){
            R odd,even,env=1,major=1,minor=R(1)/3;
            bool hit=o.c[1]<target[1];
            if(!hit)MUST(target[1]<o.c[1]);
            for(int n=1;n<=K+1;n++){
                env=env*5/n;major=major*20/n;minor=minor*2/(5*(n+1));
                if(n<=K){
                    R p=dim(g,n)*weight(g,n)*o.c[n];
                    (n%2?odd:even)+=p;
                    if(g){MUST(p<env);if(hit)MUST(o.c[n]<target[n]);}
                }else if(g){
                    MUST(pow4(2*major)<minor && minor<env);
                    MUST(sq(n+1)*pow4(major)<env);
                    MUST(5*(n+2)*pow4(R(20)/(n+1))<2);
                }
            }
            if(hit && !first)first=k;
            MUST(o.tail<dec("1e-30"));
            R test=5*odd+even;
            if(test+5*o.tail<1)local=k;
            else MUST(1<test);
            cout<<"step "<<g<<" "<<z<<" "<<k;
            for(int j=1;j<=3;j++)cout<<" "<<show(o.c[j],23);
            cout<<" "<<show(odd,23)<<" "<<show(even,23)<<"\n";
            if(local||k==24)break;
            o.step();
        }
        cout<<"entry "<<g<<" "<<z<<" "<<first<<" "<<local<<"\n";
        MUST(g?(first>0 && local>=first):(!first && !local));
    }
}
// SU(2) word as top row (a,b). Store a(0), b'(0), a''(0).
struct C {R x,y;};
C conjg(C a){return {a.x,0-a.y};}
C operator-(C a){return {0-a.x,0-a.y};}
C operator+(C a,C b){return {a.x+b.x,a.y+b.y};}
C operator*(C a,C b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
R norm2(C a){return sq(a.x)+sq(a.y);}
void zero(C z){MUST(arb_contains_zero(z.x.v) && arb_contains_zero(z.y.v));}
struct Jet{C a,b,d;};
Jet inv(Jet w){return {conjg(w.a),-w.b,conjg(w.d)};}
Jet operator*(Jet l,Jet r){
    C u=l.b*conjg(r.b);
    return {l.a*r.a,l.a*r.b+l.b*conjg(r.a),l.d*r.a+l.a*r.d+(-u)+(-u)};
}
int inc(int x,int a,int N){
    int m=1;for(int j=0;j<a;j++)m*=N;
    return x+(x/m%N==N-1?1-N:1)*m;
}
void witness(){
    ifstream in("trial.txt");map<array<int,5>,C> trial;
    for(int i=0;i<8;i++)for(int s=0;s<8;s++)for(int j=0;j<2;j++)for(int k=0;k<2;k++)for(int a=0;a<4;a++){
        int odd=(i%2)+2*j+4*k+8*((s+j+k)%2);
        if(odd==(1<<a))continue;
        long X,Y;MUST(in>>X>>Y);trial[{i,s,j,k,a}]=C{X,Y};
    }
    string extra;MUST(!(in>>extra) && trial.size()==960);
    constexpr int V=4096;
    vector<array<Jet,4>> w(V);
    int pairs=0;R length,curv;
    for(int x=0;x<V;x++){
        int i=x%8,j=x/8%8,k=x/64%8,l=x/512,s=(j+k+l)%8;
        int odd=i%2+2*(j%2)+4*(k%2)+8*(l%2);
        for(int a=0;a<4;a++){
            R t=R(a?i:(i==7?-8*s:0))/16;
            C u{cosp(t),sinp(t)},b;
            if(odd==(1<<a)){
                // Solve b'(U1 U2)=0 in the matrix entries themselves.
                Jet f=w[x-(1<<(3*a))][a];
                b=-(conjg(f.a)*f.b*conjg(u));pairs++;
            }else b=trial.at({i,s,j%2,k%2,a})*conjg(u);
            R speed=norm2(b);length+=speed;
            w[x][a]={u,b,-(C{speed,0}*u)};
            if(odd==(1<<a)){
                Jet f=w[x-(1<<(3*a))][a]*w[x][a];zero(f.b);zero(f.d);
            }
        }
    }
    MUST(pairs==1024);
    C flux{cosp(R(1)/16),sinp(R(1)/16)};
    for(int x=0;x<V;x++)for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){
        Jet p=w[x][a]*w[inc(x,a,8)][b]*inv(w[inc(x,b,8)][a])*inv(w[x][b]);
        zero(p.a+(-(a?C{1,0}:flux)));
        curv+=0-p.d.x;
    }
    MUST(0<length && curv/length<dec("-.0003228"));
    cout<<"trial "<<pairs<<" "<<show(1-flux.x)<<" "<<show(curv/length)<<"\n";
}
// All cochains, including both seams. For each quartet, separate signed
// responses in an explicit finite Gibbs model on a four-configuration sample.
void slides(int N){
    int n=N*N*N*N,checks=0,quartets=0;
    for(int a=0;a<2;a++)for(int s=0;s<N*N;s++){
        int u=inc(s,a,N);
        auto flip=[&](int x,int b){return b==1-a && x%(N*N)==u;};
        for(int x=0;x<n;x++)for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
            bool cob=flip(x,i)^flip(inc(x,i,N),j)^flip(inc(x,j,N),i)^flip(x,j);
            MUST(cob==(j==1 && (x%(N*N)==s || x%(N*N)==u)));checks++;
        }
    }
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
        vector<int> t;for(int k=0;k<4;k++)if(k!=i && k!=j)t.push_back(k);
        vector<int> seen(n);
        auto even=[&](int x,int a){for(int k=0;k<a;k++)x/=N;return x%2==0;};
        for(int x=0;x<n;x++)if(even(x,t[0])&&even(x,t[1])){
            quartets++;
            int avoid=inc(x,0,N)%(N*N);
            for(int y:{x,inc(x,t[0],N),inc(x,t[1],N),inc(inc(x,t[0],N),t[1],N)}){
                MUST(j!=1 || y%(N*N)!=avoid);
                MUST(++seen[y]==1);
            }
        }
        for(int z:seen)MUST(z==1);
    }
    MUST(4*quartets==6*n);
    cout<<"slide "<<N<<" "<<checks<<" "<<quartets<<"\n";
}
// Test covariance cancellation against direct weighted averages.
void covariance(){
    R m[4],mH[4],h,total,plain,twisted,a=R(23)/8;
    for(int x=0;x<4;x++){
        R w=ex(R(x)/7),H=ex(R(3-x*x)/5),B;
        total+=w;h+=w*H;
        for(int i=0;i<4;i++){
            R X=cosp(R((i+1)*(x+2))/11);
            m[i]+=w*X;mH[i]+=w*H*X;B+=((i?R(0):a)-1)*X;
        }
        plain+=w*B;twisted+=w*H*B;
    }
    R direct=(twisted/h-plain/total)*h/(h+total),connected;
    for(int i=0;i<4;i++)connected+=((i?R(0):a)-1)*(mH[i]-m[i]*h/total)/(total+h);
    MUST(arb_overlaps(direct.v,connected.v) && !arb_contains_zero(direct.v));
    cout<<"quartet "<<show(direct)<<"\n";
}
// New countertest. A commutator of near-identity holonomies allows
// a smaller uniform flux. Use general quaternion jets, without assuming
// that the background is stationary or that any two links commute.
struct U {C a,b;};
U unit(){return {{1,0},{0,0}};}
U adj(U x){return {conjg(x.a),-x.b};}
U operator*(U x,U y){return {x.a*y.a+(-(x.b*conjg(y.b))),x.a*y.b+x.b*conjg(y.a)};}
U operator+(U x,U y){return {x.a+y.a,x.b+y.b};}
U scale(const R& c,U v){return {C{c,0}*v.a,C{c,0}*v.b};}
U powerU(U x,int n){U p=unit();while(n--)p=p*x;return p;}
void iszero(U x){zero(x.a);zero(x.b);}
struct Motion {U p,d,h;};
Motion adj(Motion x){return {adj(x.p),adj(x.d),adj(x.h)};}
Motion operator*(Motion x,Motion y){
    return {x.p*y.p,x.d*y.p+x.p*y.d,x.h*y.p+scale(2,x.d*y.d)+x.p*y.h};
}
void deform(){
    R v=1/root(65537),c=256*v;
    U X={{c,0},{0,v}},Y={{c,0},{v,0}},W=Y*X*adj(Y)*adj(X);
    MUST(0<W.a.y);
    R alpha;arb_acos(alpha.v,W.a.x.v,prec);
    R theta=(4*pi()-alpha)/64;
    R sn,cs;arb_sin_cos(sn.v,cs.v,theta.v,prec);
    U axis=W;axis.a.x=0;
    U T=scale(sn/root(1-sq(W.a.x)),axis);T.a.x=cs;
    iszero(powerU(adj(T),64)+scale(-1,W));
    U I=unit(),A[9],B[8],step=powerU(adj(T),8);
    A[0]=X;
    for(int s=0;s<8;s++){
        B[s]=s==7?Y:I;
        A[s+1]=adj(B[s])*step*A[s]*B[s];
    }
    iszero(A[8]+scale(-1,X));
    // 16 identical lifts of each reduced point.
    using Index=array<int,4>;
    map<Index,array<Motion,4>> links;
    ifstream f("trial.txt");int pairs=0;R length,Q;
    auto next=[](Index p,int a){
        if(!a)p[0]=(p[0]+1)%8;
        else {p[1]=(p[1]+1)%8;if(a<3)p[a+1]^=1;}
        return p;
    };
    for(int i=0;i<8;i++)for(int s=0;s<8;s++)for(int j=0;j<2;j++)for(int k=0;k<2;k++){
        Index p{i,s,j,k};
        int odd=i%2+2*j+4*k+8*((s+j+k)%2);
        for(int a=0;a<4;a++){
            U u=a?powerU(T,i)*B[s]:(i==7?A[s]:I);
            U velocity;
            if(odd==(1<<a)){
                Index b=p;
                if(!a)b[0]--;
                else {b[1]--;if(a<3)b[a+1]^=1;}
                MUST(next(b,a)==p);
                auto m=links.at(b)[a];
                velocity=scale(-1,adj(m.p)*m.d);pairs++;
            }else{
                long x,y;MUST(f>>x>>y);
                velocity=U{{0,0},{x,y}};
            }
            R n=norm2(velocity.a)+norm2(velocity.b);
            length+=n;links[p][a]={u,velocity*u,scale(0-n,u)};
        }
    }
    string extra;MUST(!(f>>extra) && pairs==64 && links.size()==256);
    int checked=0;
    for(const auto& [p,w]:links)for(int a=0;a<4;a++){
        if(!(p[0]%2+p[1]%2+p[2]+p[3])){
            Motion m=w[a]*links.at(next(p,a))[a];iszero(m.d);iszero(m.h);checked++;
        }
        for(int b=a+1;b<4;b++){
            Motion loop=w[a]*links.at(next(p,a))[b]*adj(links.at(next(p,b))[a])*adj(w[b]);
            iszero(loop.p+scale(-1,a?I:T));
            Q+=0-loop.h.a.x;
        }
    }
    MUST(checked==64 && 0<length && Q<0 && 1-cs<dec(".0192147"));
    cout<<"perturbed "<<show(1-cs)<<" "<<show(Q/length)<<"\n";
}
void areas(){
    for(int g:{1,0})for(int n:{2,4,8,16,32}){
        R rho=5*(g?th(R(1)/5):mean(1,R(4)/5)),lambda=0-ln(rho),A=sq(n);
        R logbound=ln((2-g)*A/5)-lambda*A;
        MUST(0<lambda && ln(2)+logbound<ln(4*(2-g)/(5*lambda))-1-lambda*A/2);
        cout<<"area "<<g<<" "<<n<<" "<<show(logbound)<<"\n";
    }
}
int main(int argc,char** argv){
    MUST(argc==2);prec=stoi(argv[1]);MUST(prec==256 || prec==512);
    flint_set_num_threads(1);
    try{
        deform();areas();thresholds();for(int n:{2,4,6,8})slides(n);covariance();witness();
        determinants();bridge();grid();cout<<"PASS\n";
    }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
    flint_cleanup_master();
}
