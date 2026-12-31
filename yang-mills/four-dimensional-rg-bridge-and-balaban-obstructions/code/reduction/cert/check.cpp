#include <grproof/v5/validated_kernel.hpp>
#include <flint/arb_hypgeom.h>
#include <fstream>
#include <iostream>
#include <map>
using namespace grproof;
using R = Arb;
using V = std::vector<R>;
using std::cout;
R ln(const R& x){R y; arb_log(y.v,x.v,precision); require(y.finite(),"log");return y;}
R ex(const R& x){R y; arb_exp(y.v,x.v,precision);require(y.finite(),"exp");return y;}
R sn(const R& x){R y; arb_sin_pi(y.v,x.v,precision);return y;}
R cs(const R& x){R y; arb_cos_pi(y.v,x.v,precision);return y;}
R sq(const R& x){return power(x,2);}
R fourth(const R& x){return power(x,4);}
R ash(const R& x){R y;arb_asinh(y.v,x.v,precision);return y;}
void put(const char *id,const R& x){
    require(x.finite() && arb_rel_accuracy_bits(x.v)>=150, id);
    cout<<" "<<id<<"="<<x.canonical(42);
}
// Pair one periodic direction against the antiperiodic one, before summation.
R ell(const R& x){
    R q=ex(-x);
    return 2*ln((1-q)/(1+q));
}
R finiteG(int L){
    R s=0;
    V p(L+1);
    for(int j=0;j<=L;++j)p[j]=sq(sn(R(j)/(2*L)));
    auto mult=[L](int j){return (j==0||j==L)?1:2;};
    for(int i=0;i<=L;i++)
      for(int j=0;j<=L;j+=2)
        for(int k=0;k<=j;k+=2){
            if(i+j+k==0)continue;
            int w=mult(i)*mult(j)*mult(k)*(j==k?1:2)*(i%2?1:3);
            s=s+w*ell(2*L*ash(sqrt(p[i]+p[j]+p[k])));
        }
    return sqrt(2*pi())*ex(s)/2;
}
R infinityG(){
    // max norm < 23, store squared doubled lengths with multiplicities
    constexpr int B=23;
    std::map<int,int> count;
    for(int i=-2*B+1;i<2*B;++i)
      for(int j=-B+1;j<B;++j)
        for(int k=-B+1;k<B;++k)
          if(i||j||k) count[i*i+4*j*j+4*k*k]+=(i%2?1:3);
    R s=0;
    for(auto [n,m]:count)s=s+m*ell(pi()*sqrt(R(n)));
    R tail=40*power(2*B+3,3)*ex(-2*B*pi());
    require(tail<R("1e-55") && 8*ex(-2*pi())<R(1)/2,"limit tail");
    return sqrt(2*pi())*ex(inflate(s,tail))/2;
}
R margin(const R& b){return (11*ln(b)/sq(pi())-1+1/sq(b))/3;}
void constants(){
    std::map<int,R> g;
    for(int L=2;L<=64;L++)if(L<=18||L==32||L==64){
        g[L]=finiteG(L); cout<<"G "<<L;put("value",g[L]);cout<<"\n";
        if(L%2==0 && L>=4)require(g.at(L/2)<g[L],"small doubling");
    }
    R limit=infinityG();
    require(limit>g.at(64),"limit");
    cout<<"G inf";put("value",limit);cout<<"\n";
    require(4*ash(1/sqrt(R(2)))>R(5)/2 && 4/ex(pi())>R(1)/8,"elementary bounds");
    R breaker=10240*power(R(10),5)*ex(-25);
    require(breaker<1 && power(R(11)/10,5)*ex(-R(5)/2)<1,"large doubling");
    R lo=R(19)/10,hi=2;
    for(int j=0;j<170;++j){
        R x=(lo+hi)/2, m=margin(x);
        if(m>0)hi=x;
        else {require(m<0,"root bisect");lo=x;}
    }
    require(margin(lo)<0 && margin(hi)>0 && margin(R(3)/2)<0 && margin(2)>0,"margin");
    cout<<"AF";put("b",hull(lo,hi));put("c",11*ln(2)/(3*sq(pi())));
    put("gap",margin(2));put("below",margin(R(3)/2));put("large",breaker);cout<<"\n";
    for(int L:{2,3,4,8,16,32,64}){
        R V=fourth(L), z=cs(1/(4*sq(L)));
        R cost=16*V*(1-z)-V*(1-cs(1/sq(L)));
        // bounds from trace and convexity on the transverse space
        R low=((16*V-1)*(1-z)/2 + (V-1)*ln(z)/2 +3*V*ln(z))/2;
        R high=-(16*V-1)*ln(z)/4+3*V*ln(z)/2;
        require(cost>0 && low>0 && high>low,"U1 signs");
        cout<<"U "<<L;put("cost",cost);put("low",low);put("high",high);cout<<"\n";
    }
}
// Charged, left-invariant link variations in a Landau gauge.
void flux(int L,int m){
    int n=L*L*4,period=L*L;
    bool tri=L==8 && m==4;
    std::ifstream input("cert/flux"+std::to_string(L)+"_"+std::to_string(m)+".txt");
    using Site=std::array<int,4>;
    auto index=[L](Site p){return ((p[0]*L+p[1])*2+p[2])*2+p[3];};
    auto next=[L,tri](Site p,int a){
        if(tri && a){
            p[1]=(p[1]+1)%L;
            if(a<3)p[a+1]^=1;
        }else p[a]=(p[a]+1)%(a<2?L:2);
        return p;
    };
    auto phase=[L,tri](Site p,int a){return a==0 && p[0]==L-1?-L*p[1]:((a==1||(tri && a))?p[0]:0);};
    std::vector<Acb> root(period);
    for(int i=0;i<period;i++){
        R t=R(2*m*i)/period;root[i]=Acb(cs(t),sn(t));
    }
    auto rot=[&](int i){return root.at((i%period+period)%period);};
    std::vector<Site> box;
    for(int i=0;i<n;++i)box.push_back({i/(4*L),i/4%L,i/2%2,i%2});
    std::vector<std::array<Acb,4>> X(n);
    int read=0,pairs=0;
    for(auto p:box)for(int a=0;a<4;a++){
        auto even=[](Site q){return (q[0]%2+q[1]%2+q[2]%2+q[3]%2)==0;};
        if(even(next(p,a)))continue;
        long x,y; require(bool(input>>x>>y),"witness");++read;
        Acb z{R(x),R(y)};
        X[index(p)][a]=z;
        if(even(p)){
            X[index(next(p,a))][a]= -rot(-phase(p,a))*z;
            ++pairs;
        }
    }
    std::string extra;
    require(!(input>>extra) && read+pairs==4*n && 4*pairs==n,"constraints");
    R c=cs(R(m)/period),s=sn(R(m)/period),norm=0,Q=0;
    for(auto p:box)for(int a=0;a<4;a++){
        auto v=X[index(p)][a];norm=norm+sq(v.re())+sq(v.im());
        for(int b=a+1;b<4;b++){
            bool plane=a==0 && (b==1||tri);
            Acb hol=plane?Acb(c,s):Acb(R(1));
            int h=0;
            Acb sum{};
            auto edge=[&](Site q,int d,bool back){
                if(back)h-=phase(q,d);
                Acb z=rot(h)*X[index(q)][d];
                if(back)z=-z;
                Q=Q+hol.re()*(sq(z.re())+sq(z.im()))+2*(hol*sum*Acb(z.re(),-z.im())).re();
                sum=sum+z;
                if(!back)h+=phase(q,d);
            };
            edge(p,a,false);edge(next(p,a),b,false);edge(next(p,b),a,true);edge(p,b,true);
            require((h-int(plane))%period==0,"flux");
        }
    }
    require(norm>0 && Q/norm < -R(3)/10000 && 1-c < R(585)/10000,"negative mode");
    cout<<"flux "<<L<<" "<<m<<" "<<pairs;put("delta",1-c);put("Q",Q/norm);cout<<"\n";
}
// Entry j is the character multiplier (j+1)c_j for SU(2), c_j for
// either of the two opposite frequencies for U(1).
int dim(bool su,int j){return su?j+1:1;}
int wt(bool su,int j){return su?j+1:(j?2:1);}
R bessel(int n,const R& b){
    R r;arb_hypgeom_bessel_i(r.v,R(n).v,b.v,precision);
    require(r>0,"Bessel");return r;
}
R mass(bool su,const V& a,size_t start){
    R v=0;
    for(size_t j=start;j<a.size();j++)v=v+wt(su,j)*abs(a[j]);
    return upper(v);
}
V square_series(bool su,const V& a){
    int n=int(a.size());
    V b(2*n+1);
    for(int i=0;i<n;++i)for(int j=0;j<=i;++j){
        R z=a[i]*a[j]*(i==j?1:2);
        b[i+j]=b[i+j]+z;
        if(su){
            if(i-j>=2)b[i-j-2]=b[i-j-2]-z;
        }else if(j){
            b[i-j]=b[i-j]+z*(i==j?2:1);
        }
    }
    b.resize(2*n-1);
    if(su)for(int j=2*n-4;j>=0;--j)b[j]=b[j]+b[j+2];
    return b;
}
std::string sci(const R& x){
    require(x>0 && arb_rel_accuracy_bits(x.v)>=145,"relative width");
    auto t=owned_string(arb_get_str(x.v,43,ARB_STR_NO_RADIUS));
    R y(t);
    require(abs(x-y)<y*R("1e-42"),"decimal");
    return t;
}
void flow(bool su,int tenths,const R& b){
    constexpr int N=124;
    require(b>R(49)/100 && b<R(201)/10,"beta");
    V a(N+1);
    R base=bessel(su,b);
    a[0]=1;
    for(int j=1;j<=N;++j)a[j]=dim(su,j)*bessel(j+su,b)/base;
    R ratio=b/(2*(N+2+su))*sq(R(N+3)/(N+2));
    require(ratio<R(1)/10,"initial ratio");
    R E=upper(wt(su,N+1)*dim(su,N+1)*bessel(N+1+su,b)/base/(1-ratio));
    R last=0;
    for(int k=0;k<=10;++k){
        R u=a[1]/dim(su,1),inv=-(su?3:1)/(2*ln(u));
        require(u>0 && u<1 && E<u*R("1e-50"),"tail");
        cout<<"flow "<<(su?"S":"A")<<" "<<tenths<<" "<<k;
        for(int j=1;j<=3;++j)cout<<" "<<sci(a[j]/dim(su,j));
        if(k)cout<<" "<<sci(abs(inv-last))<<" "<<(inv>last?"+":"-");
        cout<<" "<<sci(E/u)<<"\n";
        if(k==10)break;
        last=inv;
        V q=square_series(su,square_series(su,a));
        if(k==0){
            R test=fourth(bessel(1+su,4*b)/bessel(su,4*b));
            require(arb_overlaps(test.v,fourth(inflate(q[1],E*4*power(mass(su,a,0)+E,3))/
                   (dim(su,1)*inflate(q[0],E*4*power(mass(su,a,0)+E,3)))).v),"independent step");
        }
        R err=upper(4*E*power(mass(su,a,0)+E,3));
        R den=inflate(q[0],err);
        require(den>0,"normalization");
        for(int j=1;j<=N;++j){
            R v=inflate(q[j],err/wt(su,j));
            a[j]=dim(su,j)*fourth(v/(dim(su,j)*den));
        }
        E=upper(fourth((mass(su,q,N+1)+err)/den));
    }
}
// Analytic enclosures for the positive Taylor representation over the full interval.
void continuous(){
    R leaf=R(1)/2000;
    require(power(R(1)/4,3)/(6*4)>leaf,"leaf");
    R rate=ex(40)/power(2,256)/leaf;
    require(rate<R("1e-55"),"uniform truncation");
    cout<<"Taylor";put("logRate",ln(rate));cout<<"\n";
}
int main(int argc,char** argv){
    try{
        require(argc==2||argc==3,"bits");
        int bits=std::stoi(argv[1]);require(bits==256||bits==512,"precision");
        precision=bits;flint_set_num_threads(1);
        cout<<"bits "<<bits<<"\n";
        continuous();
        if(argc==3){
            for(bool su:{true,false})flow(su,-1,R(std::string(argv[2])));
        }else{
        constants();
        flux(8,4);flux(8,7);flux(14,20);flux(16,26);
        for(bool su:{true,false}){
            for(int b=5;b<=200;b+=5)flow(su,b,R(b)/10);
            flow(su,23,R(23)/10);
        }
        }
        cout<<"PASS\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
    flint_cleanup_master();
}
