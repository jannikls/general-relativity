#include "shoot.hpp"
int terminal(A center,A width,A& when,A& bound){
    Path p(center);Bundle b;
    for(int j=0;j<3000 && p.x<48;++j){
        A a=p.x,z=p.q;
        auto r=p.step(1,48,54,5);
        if(!b.update(a,p.x,z,r,width))return false;
        A dq=upper(width*(abs(p.u)+b.E/(b.c*p.x)));
        A dv=upper(width*(abs(p.d)+b.E*(1+1/(b.c*p.x))/p.x));
        A v=inflate(p.v,dv),q=inflate(p.q,dq);
        A q2=q*q;
        A energy=2*v*v+q2*(q2-2);
        if(energy<A("-1e-18")){
            when=p.x; bound=upper(energy);
            return 1;
        }
        if(abs(q)<A("0.5") && energy<A("0.002")){
            A margin=abs(q+p.x*(q+v))-p.x*abs(q)*q2;
            if(margin>A("1e-22")){
                when=p.x; bound=upper(-margin);
                return 2;
            }
        }
        if(!(dq<2 && dv<100))return false;
    }
    return false;
}
struct TerminalCount{
    int leaves=0,depth=0;
    size_t box;
    std::ostringstream log;
};
void subdivide(A lo,A hi,std::string code,TerminalCount& cnt){
    int level=int(code.size())-1;
    A m=mid((lo+hi)/2),w=maxa(hi-m,m-lo);
    A t,u;
    int kind=terminal(m,w,t,u);
    if(kind){
        cnt.log<<(kind==1?"fall\t":"tail\t")<<cnt.box<<'\t'<<code<<'\t'<<lo.canonical(38)<<'\t'<<hi.canonical(38)
               <<'\t'<<t.canonical(15)<<'\t'<<u.canonical(28)<<"\n";
        cnt.leaves++;cnt.depth=std::max(cnt.depth,level);return;
    }
    if(level>44)throw std::domain_error("cannot certify "+m.str(26)+" +- "+w.str());
    subdivide(lo,m,code+"0",cnt);subdivide(m,hi,code+"1",cnt);
}
std::vector<std::pair<A,A>> ranges(){
    std::vector<std::pair<A,A>> ans;
    auto put=[&](A x,A y,int n){
        for(int i=0;i<n;++i)ans.emplace_back(x+(y-x)*i/n,x+(y-x)*(i+1)/n);
    };
    A s=seed(2);
    for(A w=1;w>A("1.1e-14");w=w/10){
        put(s-w,s-w/10,8);
        put(s+w/10,s+w,8);
    }
    put(s+1,45,448);
    return ans;
}
void scan(int id,int shards){
    Precision work(224);
    auto a=ranges();
    int n=(int(a.size())-1-id)/shards+1;
    auto counts=parallel_for_deterministic(n,2,[&](size_t j){
        auto [l,r]=a[id+j*shards];TerminalCount c;
        c.box=id+j*shards;subdivide(l,r,"1",c);
        return c;
    });
    int total=0,depth=0;
    for(const auto& c:counts){total+=c.leaves;depth=std::max(depth,c.depth);}
    std::cout<<"fall "<<id<<" stride="<<shards<<" boxes="<<n<<"/"<<a.size()
             <<" leaves="<<total<<" depth="<<depth<<" fall-or-tail\n";
    for(const auto& c:counts)std::cout<<c.log.str();
}

int main(int argc, char **argv){
    try{
        require(argc==2,"shard index");
        int n=std::stoi(argv[1]);
        require(n>=0 && n<32,"shard");
        scan(n,32);
        flint_cleanup_master();
        return 0;
    } catch (const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
