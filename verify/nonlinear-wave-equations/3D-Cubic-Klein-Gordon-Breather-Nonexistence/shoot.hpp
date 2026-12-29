#pragma once
#include <grproof/arb_core.hpp>
#include <iostream>
#include <sstream>
using namespace grproof;
using A=Arb;
using V=std::vector<A>;
A seed(int k){
    return k?A("14.10358440486898548586279892882211634656467530328477262623111847580243176763007995046166116435370011780806838429"):
             A("4.33738767997699435652210917384176146574528408297078576276188255841594736439934080342275");
}
A shot(int k,int side=0){
    A w("1e-76");
    if(side)return seed(k)+side*w/2;
    A box=inflate(seed(k),w);
    // Test even the 256-bit strip inputs against both 512-bit endpoint balls.
    Precision finer(512);
    require(box.contains(shot(k,-1)) && box.contains(shot(k,1)),"bracket containment");
    return box;
}
A maxa(A a,A b){return upper(hull(a,b));}
A mina(A a,A b){return upper(a)<upper(b)?upper(a):upper(b);}
A expo(A a){A b;arb_exp(b.v,a.v,precision);return b;}
A coeff(const V& a,const V& b,int n){
    A c;
    for(int i=0;i<=n;++i)arb_addmul(c.v,a[i].v,b[n-i].v,precision);
    return c;
}
// Q and its first shooting variation. All boxes include the Taylor tails.
struct Path{
    A x=0,q,v=0,u=1,d=0;
    explicit Path(A b):q(b){}
    struct Range{A q,v,u,d;};
    Range step(int dir,A stop,int n,int divisor=5){
        bool origin=arb_is_zero(x.v);
        A inv=origin?A(0):1/x;
        A B=mid(1/(2*inv+2*(1+abs(q)+sqrt(abs(v)))));
        A M=upper(abs(q)+B*abs(v)+A("0.001"));
        A D=upper(abs(u)+B*abs(d)+A("0.001"));
        A f=B*inv;
        require(f+(1+f)*B*B*(1+3*M*M)/2<1,"Taylor disk");
        A h=B/divisor;
        bool end=!(x+h<stop);
        if(end)h=stop-x;
        A r=h/B;
        require(r>0 && r<A("0.35"),"step length");
        V Q(n+1),H(n+1),sq(n);
        Q[0]=q;Q[1]=v;H[0]=u;H[1]=d;
        A oldq,oldh;
        for(int j=0;j<n-1;++j){
            sq[j]=coeff(Q,Q,j);
            auto add=[&](V& p,A val,A& old){
                val=val*dir;
                p[j+2]=origin?val/((j+2)*(j+3)):(val+inv*old)/((j+1)*(j+2))-inv*p[j+1];
                old=val;
            };
            add(Q,Q[j]-coeff(sq,Q,j),oldq);
            add(H,H[j]-3*coeff(sq,H,j),oldh);
        }
        A T=power(r,n+1)/(1-r);
        auto eval=[&](V& p,A& a,A& b,A& ra,A& rb,A bound){
            A y=p[n],t,ya=abs(y),ta;
            for(int j=n-1;j>=0;--j){
                t=t*h+y;y=y*h+p[j];
                if(j>=1){ta=ta*h+ya;ya=ya*h+abs(p[j]);}
            }
            A err=T*bound,der=err*(n+1/(1-r))/h;
            ra=inflate(p[0],upper(ya*h+err));
            rb=inflate(p[1],upper((ta+(ta))*h+der));
            a=inflate(y,upper(err));b=inflate(t,upper(der));
        };
        Range out;
        eval(Q,q,v,out.q,out.v,M);eval(H,u,d,out.u,out.d,D);
        x=end?stop:x+h;
        return out;
    }
    A U()const{return x*q;}
    A Y()const{return q+x*v;}
    A robin()const{return U()+Y();}
    A P()const{return x*u;}
    A Z()const{return u+x*d;}
};
struct Bundle {
    A c=1,E=0;
    // E bounds the norm of the nonlinear remainder divided by |delta|.
    bool update(A x,A t,A q,Path::Range r,A width){
        A h=t-x,scale=mid(sqrt(1+3*q*q));
        A old=upper(E*maxa(1,scale/c));c=scale;
        A L=upper(abs(1+c*c-3*r.q*r.q)/(2*c));
        A g=upper(expo(L*h)),trial=upper(2*g*old+A("1e-48"));
        for(int i=0;i<8;i++){
            A z=upper(abs(r.u)+trial);
            A y=mina(t*z,t*upper(abs(r.u))+trial/c);
            A F=upper((3*abs(r.q)+width*z)*width*z*y);
            A next=upper(g*(old+h*F));
            if(next<trial){E=next;return true;}
            if(!(next<A("1e26")))return false;
            trial=upper(2*next);
        }
        return false;
    }
};
bool fall(A center,A width,A& when,A& bound){
    Path p(center);Bundle b;
    for(int j=0;j<3000 && p.x<48;++j){
        A a=p.x,z=p.q;
        auto r=p.step(1,48,70,5);
        if(!b.update(a,p.x,z,r,width))return false;
        A dq=upper(width*(abs(p.u)+b.E/(b.c*p.x)));
        A dv=upper(width*(abs(p.d)+b.E*(1+1/(b.c*p.x))/p.x));
        A v=inflate(p.v,dv),q=inflate(p.q,dq);
        A q2=q*q;
        A energy=2*v*v+q2*(q2-2);
        if(energy<A("-1e-18")){
            when=p.x; bound=upper(energy);
            return true;
        }
        if(!(dq<2 && dv<100))return false;
    }
    return false;
}
struct Count{
    int leaves=0,depth=0;
    size_t box;
    std::ostringstream log;
};
void split(A lo,A hi,std::string code,Count& cnt){
    int level=int(code.size())-1;
    A m=mid((lo+hi)/2),w=maxa(hi-m,m-lo);
    A t,u;
    if(fall(m,w,t,u)){
        cnt.log<<"leaf\t"<<cnt.box<<'\t'<<code<<'\t'<<lo.canonical(38)<<'\t'<<hi.canonical(38)
               <<'\t'<<t.canonical(15)<<'\t'<<u.canonical(28)<<"\n";
        cnt.leaves++;cnt.depth=std::max(cnt.depth,level);return;
    }
    if(level>44)throw std::domain_error("cannot certify "+m.str(26)+" +- "+w.str());
    split(lo,m,code+"0",cnt);split(m,hi,code+"1",cnt);
}
A zone(){return A("1e-14");}
std::vector<std::pair<A,A>> boxes(){
    std::vector<std::pair<A,A>> ans;
    auto put=[&](A x,A y,int n){
        for(int i=0;i<n;++i)ans.emplace_back(x+(y-x)*i/n,x+(y-x)*(i+1)/n);
    };
    A p=1;
    for(int k=0;k<2;k++){
        A s=seed(k);
        put(p,s-1,k?160:60);
        for(A w=1;w>A("1.1e-14");w=w/10){
            put(s-w,s-w/10,8);
            put(s+w/10,s+w,8);
        }
        p=s+1;
    }
    put(p,21,120);
    put(21,A("29.05"),224);
    return ans;
}
void sweep(int id,int shards){
    Precision work(224);
    auto a=boxes();
    int n=(int(a.size())-1-id)/shards+1;
    auto counts=parallel_for_deterministic(n,8,[&](size_t j){
        auto [l,r]=a[id+j*shards];Count c;
        c.box=id+j*shards;split(l,r,"1",c);
        return c;
    });
    int total=0,depth=0;
    for(const auto& c:counts){total+=c.leaves;depth=std::max(depth,c.depth);}
    std::cout<<"fall "<<id<<" stride="<<shards<<" boxes="<<n<<"/"<<a.size()
             <<" leaves="<<total<<" depth="<<depth<<" 4E<-1e-18\n";
    for(const auto& c:counts)std::cout<<c.log.str();
}
void branch(int k){
    Precision prec(480);
    Path p(shot(k));Bundle b;
    for(int j=0;j<1000 && p.x<16;++j){
        A x=p.x,z=p.q;
        auto r=p.step(1,16,148);
        require(b.update(x,p.x,z,r,3*zone()),"variation tube");
        require(abs(r.q)<20 && abs(r.v)<500 && abs(r.u)+b.E<A("1e10"),"core bound");
    }
    require(arb_equal_si(p.x.v,16) && abs(p.U())<A("2e-6") && (!k || p.U()<A("-1e-6")) && abs(p.Y())<A("2e-6"),"tail data");
    A sign=k?1:-1;
    require(sign*p.P()>100000 && sign*p.Z()>100000 && abs(p.P())<1000000 && abs(p.Z())<1000000 && b.E<1,"crossing");
    std::cout<<"branch "<<k<<" U "<<p.U().str()<<" Y "<<p.Y().str()<<" P "<<p.P().str()<<" Z "<<p.Z().str()<<" E "<<b.E.str()<<"\n";
}
A top(int k){return k?A("0.182807886"):A("0.602183612");}
