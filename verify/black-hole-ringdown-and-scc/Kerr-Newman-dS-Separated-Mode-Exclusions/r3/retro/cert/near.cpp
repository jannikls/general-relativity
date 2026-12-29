// Real-part circle with a Poisson-chosen analytic gauge.
// Job i covers one 0.01 spin slab (up to spin 0.30).
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using R=Arb; using Z=Acb;
R sq(const R& x){
    R t;
    arb_sqr(t.v,x.v,precision);
    if(!arb_is_nonnegative(t.v)) arb_nonnegative_part(t.v,t.v);
    return t;
}
R pos(const R& x){R t;arb_nonnegative_part(t.v,x.v);return t;}
R real_sq(const Z& x){return sq(x.re())-sq(x.im());}
struct Arc{
    R p,y,jr,ji,weight;
    Z c0,c1;
};
struct Proof{
    const R b=R(63)/64,d=-4-b,H=d*d-4*b-3,D=(3-b)/2,C=(3-d)/2,rho=sqrt(D);
    const R g=R(28)/10000;
    R a,W,L,xi,omega;
    int cells=0,arcs=0;
    std::vector<Arc> mesh[3];
    Proof(R lo,R hi):a(hull(lo,hi)),W(sq(a)),L(1/(W+H)),xi(a*(1+L*W)),omega(xi/(1+W)){
        require(g<L*(1-b)*(1-d)/(1+W)&&g<L*(3-b)*(3-d)/(9+W)
           &&L*(1-b)*(3-b)*(b-d)/(4*(b*b+W))<g,"half-index");
    }
    void make_mesh(int n,std::vector<Arc>& tab){
        R h=pi(),prev=0,factor=(rho+1)/(rho-1);
        tab.reserve(n);
        for(int i=1;i<=n;++i){
            R low=power(R(i-1)/n,3),high=power(R(i)/n,3),arg=h*hull(low,high),sn,cs;
            arb_sin_cos(sn.v,cs.v,arg.v,precision);
            Z x=Z(rho)*Z(cs,sn),c=Z(C)-x,P=x*(1-x)*(Z(D)-x);
            Z Y=(Z(D)-2*Z(1+D)*x+3*x*x)/(2*c)+P/(4*c*c);
            Z J=1/(Z(4*L)*c),S=J*(3-2*x)*(3-2*x);
            require(S.re()>0&&J.re()>0,"angular and mass signs");
            R p=sq(rho-1)+2*rho*(1-cs);
            require(p>0,"kinetic sign");
            Z unit=1/(Z(8*L)*c*x);
            Z k0=((3-2*x)*(3-2*x)+Z(W))*unit;
            Z k1=4*(1-x)*(2-x)*unit*Z(omega);
            R cumulative=1;
            if(i<n){
                R z=h*high/2,angle;
                arb_tan(angle.v,z.v,precision);
                angle=angle*factor;
                arb_atan(angle.v,angle.v,precision);
                cumulative=2*angle/h;
            }
            R weight=(cumulative-prev)/(D-1);
            require(weight>0,"Poisson arc");
            tab.push_back({p,Y.re(),J.re(),abs(J.im()),weight,k0,k1});
            prev=cumulative;
        }
    }
    bool test(int level,const R& du,int m){
        auto& table=mesh[level];
        if(table.empty())make_mesh(512<<(2*level),table);
        R u=omega+du,B=(8*omega+(9+W)*du)/(2*L*(3-b)*(3-d));
        R A=(1+W)*du/(2*L*(1-b)*(1-d));
        R target=abs(A+B),w=W*sq(u);
        R base=sq(1+L*W-a*u);
        require(u>0&&w*(1+L*W)<1,"angular domain");
        R lin=sqrt(1-w*(1+L*W)),shift=2*g*(xi+W*abs(u)),g2=sq(g);
        R h=m?R(1)/m:R(0),sum1=0,sum2=0;
        for(auto& z:table){
            Z k=z.c1+z.c0*Z(du);
            R c0=z.p*z.jr*base+real_sq(k);
            R c1=z.p*(z.jr*lin-shift*z.ji)-2*g*abs((k*z.c0).im());
            R c2=pos(z.p*(z.y+z.p/4+g2*W*z.jr)+g2*pos(real_sq(z.c0)));
            R u1=lower(c0+c1-c2),u2=lower(c0+h*(c1-h*c2));
            if(!(u1>0&&u2>0))return false;
            sum1=sum1+z.weight*sqrt(u1);
            sum2=sum2+z.weight*sqrt(u2);
        }
        if(!(sum1>target&&sum2>target))return false;
        ++cells;arcs+=int(table.size());return true;
    }
    void slab(R lo,R hi,int m,int depth=0){
        R du=hull(lo,hi);
        if(test(0,du,m)||(depth>=2&&test(1,du,m))||(depth>=5&&test(2,du,m)))return;
        if(depth>=10)throw std::runtime_error("unresolved a="+a.str()+" du="+du.str()+" m="+std::to_string(m));
        R x=(lo+hi)/2;
        slab(lo,x,m,depth+1);
        slab(x,hi,m,depth+1);
    }
    std::string run(int group){
        auto check=[&](int l,int r,int m){slab(R(l)/10000,R(r)/10000,m);};
        // m=0 here denotes no upper limit on the positive azimuthal number.
        if(group<13){
            R maxdu=R(1)/8-lower(omega);
            if(!(maxdu>R(".03")))maxdu=R(".031");
            slab(R(".003"),maxdu,0);
        } else {
            check(30,90,0);
            check(90,110,3);
            check(110,160,2);
            check(160,310,1);
        }
        return std::to_string(cells)+" "+std::to_string(arcs);
    }
};
int main(int argc,char**argv){
    try{
        Precision precision256(256);
        require(argc==2,"job index");
        int group=std::stoi(argv[1]);require(group>=0&&group<30,"spin slab");
        auto jobs=parallel_for_deterministic(8,8,[&](size_t k){
            int lo=group*16+2*int(k),hi=lo+2;
            return Proof(R(lo)/1600,R(hi)/1600).run(group);
        });
        std::cout<<group;for(auto& x:jobs)std::cout<<" "<<x;
        std::cout<<"\n";
        flint_cleanup_master();return 0;
    }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
