// Weighted Liouville estimate at the exact prograde frequency.
#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using R=Arb; using Z=Acb;
R sq(const R& x){ R t;arb_sqr(t.v,x.v,precision);return t; }
R pos(const R& x){R t;arb_nonnegative_part(t.v,x.v);return t;}
struct Proof{
    const R b=R(63)/64,d=-4-b,H=d*d-4*b-3,D=(3-b)/2,C=(3-d)/2,rho=sqrt(D);
    const R c1=3*b+d*(4*b+3),G=R(28)/10000;
    R r0,a,W,L,xi,omega,U,v,B,lam,coef,charge,base;
    int cells=0,deepest=0;
    R F(R r){return (r-b)*(r-1)*(3-r)*(r-d);}
    R N(R r){return -2*H*sq(r)-3*c1*r+12*b*d;}
    R spin2(R r){return (sqrt(sq(H)+sq(N(r))/(4*F(r)))-H)/2;}
    explicit Proof(int cell){
        auto at=[](int k){return (R(10111)+R(389)*k/1024)/10000;};
        R lo=at(cell),hi=at(cell+1);r0=hull(lo,hi);
        R Np=-4*H*r0-3*c1,Fp=-4*power(r0,3)+2*H*r0+c1;
        require(N(r0)>0&&2*Np*F(r0)<N(r0)*Fp,"prograde monotonicity");
        W=hull(spin2(lo),spin2(hi));a=sqrt(W);
        if(cell==0)require(spin2(lo)>sq(R(".435")),"upper spin end");
        if(cell==1023)require(spin2(hi)<sq(R(".38")),"lower spin end");
        L=1/(W+H);xi=1+L*W;omega=a*xi/(1+W);
        R rad=sqrt(L*F(r0));
        U=xi*(rad-a*(r0-1)*(r0+1))/((1+W)*(sq(r0)+W+a*rad));
        require(U>R(".002")&&U<R(".0055"),"overlap");
        v=omega+U;B=xi-a*v;lam=sq(B);coef=sq(v)+L*lam;
        charge=(-3*L*b*d-W)*lam/sq(r0);
        R z=R(99)/100;
        require(B>0&&charge>0&&coef*(z+2*r0)*z-charge>0&&3-2*rho>z,"analytic square root");
        R Ap=1/(2*L*(1-b)*(1-d)),Ac=1/(2*L*(3-b)*(3-d));
        R mass=(1+W)*U*Ap+(8*omega+(9+W)*U)*Ac;
        base=((1+W)*Ap+(9+W)*Ac)/mass;
        require(mass>0&&base>0&&base<190&&L*W<R(".02"),"residue scale");
    }
    bool check(R lo,R hi){
        R h=pi()*hull(lo,hi),sn,cs;
        arb_sin_cos(sn.v,cs.v,h.v,precision);
        Z x=Z(rho)*Z(cs,sn),c=Z(C)-x,r=3-2*x,P=x*(1-x)*(Z(D)-x);
        R p=sq(rho-1)+2*rho*(1-cs),p1=2*x.im(),p2=2*x.re();
        if(!(p>0))return false;
        Z Y=(Z(D)-2*Z(1+D)*x+3*x*x)/(2*c)+P/(4*c*c);
        Z J=1/(Z(4*L)*c),S=J*r*r;
        Z unit=1/(Z(8*L)*c*x),k0=(r*r+Z(W))*unit;
        Z k=4*(1-x)*(2-x)*unit*Z(omega)+Z(U)*k0;
        Z q=Z(coef)*r*(r+Z(2*r0))-Z(charge);
        if(!q.disjoint_from_zero()||!(r-Z(r0)).disjoint_from_zero())return false;
        Z w=(r-Z(r0))*unit;
        Z A=w*w*q/Z(p);
        R M=abs(A);
        if(!(M+A.re()>0))return false;
        R chi=-A.im()/(M+A.re()),Q=1+sq(chi);
        if(!(Q>0))return false;
        R darg=(-2-4*x/(r-Z(r0))-Z(4*coef)*x*(r+Z(r0))/q+4*x/(r-Z(d))).re();
        Z phase=Z(1,chi),Jp=phase*J;
        if(!(Jp.re()>0))return false;
        Z cross=phase*k*k0/Z(p),quad=phase*k0*k0/Z(p);
        R hmax=R(1)/2,step=R(1)/5000,det=R(1)/200;
        R umax=v+hmax*step;
        R linear=Jp.re()*sqrt(1-W*sq(umax)*xi)
          -2*G*(abs(cross.im())+(a*xi+W*umax)*abs(Jp.im()));
        R cost=(phase*(Y-Z(0,p1)/2)).re()+p/4+p2/4+sq(p1)/(16*p)
          +p*Q*sq(darg)/16+pos(-(phase*S).re())/100
          +sq(G)*(W*Jp.re()+pos(quad.re()));
        R slope=2*(base*M-cross.re()+a*B*Jp.re());
        R curvature=quad.re()+W*Jp.re()-sq(base)*M;
        R shift=G*abs(quad.im());
        R posdet=slope-shift-det*pos(-curvature);
        R negdet=pos(slope+shift+hmax*step*pos(-curvature));
        R margin=linear-hmax*pos(cost)-step*negdet;
        return posdet>1&&margin>R(".01");
    }
    void cover(const R& lo,const R& hi,int depth){
        if(check(lo,hi)){++cells;deepest=std::max(deepest,depth);return;}
        if(depth>=14)throw std::runtime_error("unresolved r="+r0.str()+" angle/pi="+lo.str());
        R mid=(lo+hi)/2;cover(lo,mid,depth+1);cover(mid,hi,depth+1);
    }
    std::string run(){
        for(int i=0;i<512;++i)cover(power(R(i)/512,3),power(R(i+1)/512,3),0);
        return std::to_string(cells)+" "+std::to_string(deepest);
    }
};
int main(int argc,char**argv){
    try{
        Precision precision256(256);
        require(argc==2,"job index");
        int group=std::stoi(argv[1]);require(group>=0&&group<128,"radius slab");
        auto jobs=parallel_for_deterministic(8,8,[&](size_t k){return Proof(group*8+int(k)).run();});
        std::cout<<group;for(auto& x:jobs)std::cout<<" "<<x;
        std::cout<<"\n";
        flint_cleanup_master();return 0;
    }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
