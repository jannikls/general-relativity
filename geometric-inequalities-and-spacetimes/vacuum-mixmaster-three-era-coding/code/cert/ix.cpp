#include <grproof/v5/validated_kernel.hpp>
#include <iostream>
using namespace grproof;
using S=std::string;
using Row=std::array<Arb,3>;
Arb sq(const Arb& x){return x*x;}
Arb sum(const Row& x){return x[0]+x[1]+x[2];}
Arb norm2(const Row& x){return sq(x[0])+sq(x[1])+sq(x[2]);}
Arb expa(const Arb& x){Arb y;arb_exp(y.v,x.v,precision);return y;}
Row ric(const Row& n){
    Row a;
    for(int i=0;i<3;i++) a[i]=(sq(n[i])-sq(n[(i+1)%3]-n[(i+2)%3]))/2;
    return a;
}
struct State{Row q,m;};
struct Obs{Row p,n;};
Obs read(const State& x){
    Obs z;
    Arb a=sum(x.q);require(a>0,"expansion");
    for(int i=0;i<3;i++){
        z.p[i]=x.q[i]/a;z.n[i]=x.m[i]/a;
        require(z.n[i]>0,"wall positivity");
    }
    return z;
}
Arb eps(int bits){Arb x(1);arb_mul_2exp_si(x.v,x.v,-bits);return x;}
void point(const Obs& o){
    Arb H=1+sum(ric(o.n))-norm2(o.p);
    require(H.contains_zero() && abs(H)<eps(102),"Hamiltonian enclosure");
}
struct Series{
    arb_ptr a;
    int len;
    explicit Series(int n):a(_arb_vec_init(n)),len(n){}
    ~Series(){_arb_vec_clear(a,len);}
    Series(const Series&)=delete;
    void put(int j,const Arb& x){arb_set(a+j,x.v);}
    Arb get(int j)const{Arb x;arb_set(x.v,a+j);return x;}
};
Arb dot(const Series& a,const Series& b,int n){
    Arb x;arb_dot(x.v,nullptr,0,a.a,1,b.a+n,-1,n+1,precision);return x;
}
struct Move{State end; Obs tube; Arb dt;};
Move step(const State& x){
    Arb size=sum(x.m);
    // h is in local harmonic time, q and m already rescaled.
    Arb h=eps(4); int k=110;
    if(size<eps(2)) h=eps(3);
    if(size<eps(5)) h=eps(2);
    if(size<eps(10)) h=eps(1);
    if(size<eps(20)) h=1;
    if(size<eps(35)) h=2;
    if(size<eps(75)) {h=4;k=160;}
    if(size<eps(260)){
        // |q|_inf < 2 and |m_i| < 2^-160 by first contact.
        State y,t;
        Arb dt;
        h=16;
        for(int i=0;i<3;i++){
            t.q[i]=y.q[i]=inflate(x.q[i],eps(310));
            require(abs(t.q[i])<2,"drift");
            Arb v=h*t.q[i];
            dt=dt+v;y.m[i]=x.m[i]*expa(-2*v);
            t.m[i]=inflate(Arb(0),eps(160));
        }
        // Only a signed hull of m is needed on the drift.
        Obs z;Arb a=sum(t.q);require(a>0,"drift trace");
        for(int i=0;i<3;i++){z.p[i]=t.q[i]/a;z.n[i]=t.m[i]/a;}
        return {y,z,dt};
    }
    Series q[]={Series(k+1),Series(k+1),Series(k+1)};
    Series m[]={Series(k+1),Series(k+1),Series(k+1)};
    for(int i=0;i<3;i++){q[i].put(0,x.q[i]);m[i].put(0,x.m[i]);}
    for(int j=0;j<k;j++){
        Row d;
        for(int i=0;i<3;i++)d[i]=dot(m[i],m[i],j);
        Arb s=sum(d)/2;
        for(int i=0;i<3;i++){
            q[i].put(j+1,(d[i]-s+dot(m[(i+1)%3],m[(i+2)%3],j))/(j+1));
            m[i].put(j+1,-2*dot(q[i],m[i],j)/(j+1));
        }
    }
    Arb R=4*h;
    State y,t;
    Arb dt;
    for(int i=0;i<3;i++){
        Arb b,c,w,v,I,J;
        Arb span=hull(0,h);
        for(int j=k;j>=0;j--){
            Arb u=q[i].get(j);
            b=abs(u)+R*b;c=abs(m[i].get(j))+R*c;
            w=u+w*h;v=u+v*span;
            I=u/(j+1)+I*h;J=u/(j+1)+J*span;
        }
        require(5*R*sq(1+b)<2*(k+1) && 5*R*sq(1+c)<2*(k+1),"analytic tail");
        const Arb tail=eps(2*(k+1));
        y.q[i]=inflate(w,tail);t.q[i]=inflate(v,tail);
        Arb integral=h*inflate(I,tail);
        dt=dt+integral;
        y.m[i]=x.m[i]*expa(-2*integral);
        Arb arg=-2*span*inflate(J,tail);
        t.m[i]=x.m[i]*expa(arg);
    }
    Obs z;Arb a=sum(t.q);require(a>0,"tube trace");
    for(int i=0;i<3;i++){z.p[i]=t.q[i]/a;z.n[i]=t.m[i]/a;}
    return {y,z,dt};
}
void bounds(const Obs& z){
    auto p=z.p,n=z.n;
    require(abs(n[0])+abs(n[1])+abs(n[2])<Arb("1.32"),"n sum");
    require(norm2(p)<Arb("1.12"),"p norm");
    Row e=ric(n),b;
    for(int i=0;i<3;i++){
        int j=(i+1)%3,l=(i+2)%3;
        e[i]=e[i]+p[i]*(1-p[i]);
        b[i]=(n[i]*(3*p[i]-1)+(n[j]-n[l])*(p[l]-p[j]))/2;
    }
    require(norm2(e)+norm2(b)<Arb("2.5"),"curvature");
}
long bin(const Arb& x){
    Arb a=x*100000000;
    Arb b=lower(a),c=upper(a);
    long l=arf_get_si(arb_midref(b.v),ARF_RND_FLOOR);
    require(l==arf_get_si(arb_midref(c.v),ARF_RND_FLOOR),"bin");
    return l;
}
int neg(const Row& p){
    for(int i=0;i<3;i++)if(p[i]<0)return i;
    throw std::domain_error("no negative");
}
Arb ratio(const Row& p){
    int i=neg(p),j=(i+1)%3,k=(i+2)%3;
    return p[j]>p[k]?p[j]/p[k]:p[k]/p[j];
}
void plateau(const Obs& o,const Row& p,bool era){
    for(int i=0;i<3;i++)require(abs(p[i]-o.p[i])<Arb(".007"),"wrong plateau");
    require(abs(ratio(p)-ratio(o.p))<(era?Arb(".014"):Arb(".03")),"wrong ratio");
    for(int i=0;i<3;i++)require(abs(o.p[i]-o.p[(i+1)%3])>Arb(".12"),"tie");
}
// Full passive equations with nonconstant clock and nonzero repeated slots.
void exit_test(const Row& p,int b,const Arb& R,int leg){
    int i=(b+1)%3,k=(b+2)%3;
    for(int dir:{1,-1}){
        Arb c=dir*(Arb(3)+leg)/5, dc=Arb(dir*7)/11;
        Arb a=Arb(leg+4)/9, f=Arb(dir)/7, g=Arb(5)/13;
        Arb d=-(p[b]-p[i])*(a+f)/(p[k]-p[i])-g;
        Arb B=R*(p[b]+1)-1,I=R*(p[i]-1)+1,K=R*(p[k]-1)+1;
        Arb h=dc-2*f;
        Arb res=(B-I)*(a+f+(B+1)*h)+(K-I)*(d+g+(K-1)*h);
        Arb gap=B-K,det=gap*c;
        Arb shear=-(R-1)*(dc+2*a)/c;
        Arb error=res+det*(shear/gap);
        require(abs(det)>Arb(".04") && error.contains_zero() && abs(error)<eps(180),"exit residual");
        require(abs(res+det*(shear/gap))<eps(180) && abs(res-det*(shear/gap))>Arb(".01")
            && abs(res-(R-1)*(dc+a))>Arb(".01"),"exit mutants");
        std::swap(i,k);
    }
}
void deletions(const Row& p,const Arb& nu){
    for(int i=0;i<3;i++){
        Row n={nu,nu,nu};n[i]=0;
        require(abs(1+sum(ric(n))-norm2(p))<eps(180),"deleted constraints");
        // Even a finite series step with the altered, constrained data has zero missing slot.
        Move m=step({p,n});
        require(arb_is_zero(m.end.m[i].v) && arb_is_zero(m.tube.n[i].v),"reactivated");
        require(abs(1+sum(ric({nu,nu,nu}))-norm2(p))>eps(15),"off shell mutation");
    }
}
void run(S digits){
    Arb u=Arb(3)/2;
    int count=0;
    for(int i=2;i>=0;i--){int d=digits[i]-'0';u=d+1/u;count+=d;}
    Row guide={-u,1+u,u*(1+u)};
    State x;
    Arb nu=eps(7),tau;
    for(int i=0;i<3;i++){
        guide[i]=guide[i]/(1+u+sq(u));
        x.q[i]=Arb(1)/3+(guide[i]-Arb(1)/3)*sqrt(1+9*sq(nu)/4);
        x.m[i]=nu;
    }
    deletions(guide,nu);
    int steps=0,leg=0;
    bool seen=false;
    int mask=0;
    std::cout<<"[\""<<digits<<"\","<<bin(ratio(read(x).p))<<",[";
    plateau(read(x),guide,true);
    try{
        point(read(x));
        while(!(tau>1088)){
            require(++steps<20000,"steps");
            Arb scale=mid(sum(x.q));
            for(int i=0;i<3;i++){x.q[i]=x.q[i]/scale;x.m[i]=x.m[i]/scale;}
            Move y=step(x);
            bounds(y.tube);
            require(y.dt>0,"time");
            x=y.end;tau=tau+y.dt;
            if(leg<count){
                int b=neg(guide);
                auto& n=y.tube.n;auto& p=y.tube.p;
                for(int i=0;i<3;i++)if(i!=b)require(abs(n[i])<Arb(".02"),"passive");
                if(!(abs(p[b])>Arb(".01"))){
                    auto r=ric(n);
                    require(n[b]>Arb(".51") && r[b]-p[b]*sum(r)>Arb(".11")
                            && sum(r)<Arb("-.11"),"transversality");
                }
                Obs o=read(x);
                if(!seen && o.p[b]>0){
                    seen=true;mask|=1<<b;
                    require(o.n[b]>Arb(".52"),"weak pulse");
                    if(leg)std::cout<<",";
                    std::cout<<"["<<b<<","<<bin(tau)<<","<<bin(o.n[b]);
                }
                if(seen && sum(o.n)<Arb(".004")){
                    Arb R=1/(1+2*guide[b]);
                    exit_test(guide,b,R,leg);
                    for(int i=0;i<3;i++){
                        int v=i==b?1:-1;guide[i]=R*(guide[i]+v)-v;
                    }
                    seen=false;leg++;
                    bool era=leg==digits[0]-'0'||leg==digits[0]+digits[1]-2*'0';
                    plateau(o,guide,era);
                    require(tau<1088,"late event");
                    std::cout<<","<<bin(tau)<<","<<bin(ratio(o.p));
                    for(auto& a:o.p)std::cout<<","<<bin(a);
                    std::cout<<"]";
                }
            }
            point(read(x));
        }
    }catch(const std::exception& e){
        std::cerr<<digits<<" "<<steps<<" "<<tau.str()<<" "<<e.what()<<"\n";
        for(auto& a:x.q)std::cerr<<a.str()<<" ";
        for(auto& a:x.m)std::cerr<<a.str()<<" ";
        std::cerr<<"\n";throw;
    }
    require(mask==7 && leg==count,"coverage");
    std::cout<<"],"<<steps<<","<<bin(tau)<<"]";
}
int main(){
    try{
        flint_set_num_threads(1);
        std::cout<<"[";
        for(int b:{256,512}){
            if(b!=256)std::cout<<",";
            std::cout<<"["<<b<<",\""<<flint_version<<"\",[";
            Precision level(b);
            for(S d:{"111","112","121","122","211","212","221","222"}){
                if(d!="111")std::cout<<",";
                run(d);
            }
            std::cout<<"]]";
        }
        std::cout<<"]\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
    flint_cleanup_master();
}
