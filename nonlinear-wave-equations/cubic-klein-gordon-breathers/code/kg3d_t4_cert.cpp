// Serial outward-rounded reduction. The trajectory and adjoint runs are remote.
#include <grproof/arb_core.hpp>
#include <fstream>
#include <iostream>
#include <sstream>
using namespace grproof;
using A=Arb;
using std::string;
using std::to_string;
A sq(A a){return a*a;}
A cube(A a){return a*a*a;}
A exponential(A x){A y;arb_exp(y.v,x.v,precision);require(y.finite(),"exp");return y;}
A big_scale(){
    Integer n;fmpz_ui_pow_ui(n.v,10,30);
    A D;arb_pow_fmpz(D.v,A(10).v,n.v,precision);
    require(D.finite() && D>power(A(10),200001),"D");
    return D;
}
void need(std::istream& s,string expected){
    string got;require(bool(s>>got) && got==expected,"input tag");
}
int number(std::istream& s){
    int i;require(bool(s>>i),"integer");return i;
}
A ball(std::istream& s,string prefix){
    s>>std::ws;
    for(char c:prefix)require(s.get()==c,"input prefix");
    require(s.get()=='[',"ball");
    string z;require(bool(std::getline(s,z,']')),"ball end");
    return A("["+z+"]");
}
A interval(std::istream& s,string label,int places){
    need(s,label);string t;
    require(bool(s>>t) && t.at(0)=='[',"interval");
    auto j=t.find(','),l=t.find(']');
    require(j<l && t.substr(l+1)=="e-"+to_string(places),"decimal places");
    A lo(t.substr(1,j-1)),hi(t.substr(j+1,l-j-1));
    require(arb_equal_si((hi-lo).v,1),"unit width");
    return hull(lo,hi)/power(A(10),places);
}
struct Inputs{
    A P[2],Q[2],S[2],K;
    int leaves=0;
    Inputs(){
        std::ifstream s("bounds.txt"),j("jump.txt");
        require(s.good() && j.good(),"producer files");
        for(int k=0;k<2;k++){
            int sign=k?-1:1;
            for(int side=-1;side<=1;side++){
                need(s,"real");need(s,to_string(k));need(s,to_string(side));need(s,"nodes="+to_string(k));
                A y=sign*ball(s,"U="),r=sign*ball(s,"robin=");
                require(y>0 && y<A("1e-19"),"shooting endpoint");
                if(side<0)require(r>A("1e-60"),"shot left");
                if(side>0)require(r<0,"shot right");
                if(side==0){
                    Q[k]=interval(s,"Q"+to_string(k),40);
                    S[k]=interval(s,"S"+to_string(k),40);
                    require((2*Q[k]-sqrt(A(3))*S[k]).contains_zero(),"S normalization");
                    require(Q[k]>(k?14:4) && Q[k]<(k?15:5),"shot range");
                }
            }
        }
        for(int k=0;k<2;k++){
            P[k]=interval(s,"P"+to_string(k),31);
            A top=k?A("0.182807886"):A("0.602183612");
            require(P[k]<top && P[k]>top-A("1e-8") && P[k]>A("0.18") && P[k]<A("0.61"),"strip");
        }
        for(int k=0;k<2;k++){
            need(s,"branch");need(s,to_string(k));
            A U=ball(s,"U "),Y=ball(s,"Y "),p=ball(s,"P "),z=ball(s,"Z "),E=ball(s,"E ");
            require(abs(U)<A("2e-6") && abs(Y)<A("2e-6") && (!k || U<A("-1e-6")),"core data");
            int sign=k?1:-1;
            require(sign*p>100000 && sign*z>100000 && abs(p)<1000000 && abs(z)<1000000 && E<1,"variation");
        }
        for(int i=0;i<48;i++){
            int n=(1011-i)/48+1;
            need(s,"fall");need(s,to_string(i));need(s,"stride=48");need(s,"boxes="+to_string(n)+"/1012");
            string t;require(bool(s>>t)&&t.starts_with("leaves="),"leaves");
            std::istringstream a(t.substr(7));int count=number(a);require(count>=n&&count<100000,"splits");
            leaves+=count;
            require(bool(s>>t)&&t.starts_with("depth="),"depth");
            std::istringstream d(t.substr(6));int depth=number(d);require(depth>=0&&depth<=45,"depth bound");
            need(s,"4E<-1e-18");
        }
        for(int i=0;i<48;i++){
            need(s,"grid");need(s,to_string(i));need(s,"stride=48");
            need(s,"columns="+to_string((1729-i)/48+1)+"/1730");need(s,"Q<1e7");need(s,"dQ<1e14");
        }
        for(auto t:{"cubic","m=3","N=260","H_tail<1e-39","L_tail<1e-36"})need(j,t);
        A num=interval(j,"numerator",31),res=interval(j,"residue",31);
        K=interval(j,"K=2Res",31);
        A nu=interval(j,"half_jump_abs",31);
        require((K-2*res).contains_zero() && (num-sqrt(A(8))*K).contains_zero()
            && (nu-pi()*K/2).contains_zero() && K>A("0.606") && K<A("0.607"),"adjoint normalization");
        s>>std::ws;j>>std::ws;require(s.eof()&&j.eof(),"input length");
    }
};
struct Proof{
    A F=power(A(10),200000),D=big_scale(),eps=1/power(D,128),T=power(D,32);
    A k=sqrt(A(8)),cap=A("1e8"),A0=sqrt(A(8)/3),b=A(1)/65536;
    A C=10000,L=power(F,4),rad=power(F,8)*sq(eps),km=A("2.8");
    A qJ,qb,innerGain,realGain,phase,defect,axisCost,arcCost,eulerCost;
    void classification(){
        // e bounds m*eps before and eps after period reduction.
        A e=1/power(F,100),g=1+576*e*2;
        require(eps<e && e>0 && 4*(1-sq(e))-1>2 && 4*sq(e)<1 && sqrt(A(2))*576<900 && sqrt(A(2))*24<34,"harmonic gaps");
        require(900*sq(e)*2+3*e*g<1 && g<A("1.01"),"closed mode absorption");
        require(sqrt(A(2))*A("1.01")*49<75 && 1+(3*e*g+900*2*sq(e))*49/25<A("1.01"),"maximizer");
        require(sqrt(A(2))*cube(A("1.01"))<sq(A("1.5")) && 576*8*64*8<10000000,"shell");
        require(2*(24+A("1e7"))<A("3e7") && 3*g*(24+A("1e7"))<A("1e9"),"J");
        require(12*24*A("1e8")*e<1 && 6*A("1e16")/A("1e20")<1,"symmetry");
        require(2*24*A("1e8")*A("3e7")<A("1e18") && 34+10*A("1e18")<A("1e20"),"center");
        require(2*A("1e60")+A("1e24")<A("1e61") && A("1e61")+34<A("1e62"),"Wiener");
        A v=34,w("1e7"),d("1e8");
        require(cube(v)+2*cube(w)+3*(sq(v)+sq(w))*d+2*cube(v)<A("1e26"),"IBP");
        require(A("1e26")+6*A("1e124")*A("1e9")<A("1e150") && 24+2*A("1e150")*e<32,"high");
        require(sqrt(A(3)/2)*A("23.7")<A("29.05") && sqrt(A(3)/2)*10<14 && sqrt(A(3))*3*A("1e16")*A("1e150")<A("1e170"),"scalar");
        require((600+(30+30*30*30+1)/A(10))*A("1.21")<10000 && 30+30*30*30+1<30000,"derivative");
        require(2*A("1e174")*sq(e)<A("1e-24") && A(9)*576/4<1300,"dissipation");
        require((1+A("4e16"))*2*A("1e16")*e<A("0.5"),"zero test");
        require(sq(A(1)/4)*(1-sq(A(1)/2)/2)-2*A("1e-24")>sq(A(1)/5)
            && (A("2e10")-1)/40000/256>1300 && A("0.1")/A("2e10")-A("1e-24")>A("1e-12"),"no return");
        require(1+3*30*30<2800 && 48*A("1e170")*exponential(2800*48)<sqrt(F),"core forcing");
        require(2800*48*sqrt(F)+A("1e170")<sqrt(F)*sqrt(sqrt(F)) && A("1e6")*F*sq(e)<A("1e-22")
            && A("1e-18")/4>A("1e-22")+A("1e-24"),"fall margin");
        require(A("1e-14")+A("1e-76")<A("3e-14") && A("2e-6")+1000001*A("3e-14")+sqrt(F)*sq(e)<A("3e-6"),"shoot");
        require(sq(A("3e-6")*17/256)/2+power(A("3e-6")/16,4)/4<A("1e-12"),"no rebound");
        require((A("3e-6")+A("1e170")*sq(e))*4/3<A("5e-6") && 3*sq(A("5e-6")/16)<A("1e-11"),"tail");
        require(2*99999-2*A("1e-11")*1000001>100000 && 10*sqrt(F)<F
            && 100*A("1e10")*F+A("1e150")<sq(F),"eta");
    }
    void geometry(){
        A d=2*b,s=sqrt(A(2));
        require(2*A("1e-57")/sq(A(48))<A("1e-60"),"48 Robin");
        require((48-2/A("0.12"))*2000/s>256+1 && 1/(3000/s+16)>d,"cone");
        axisCost=23*(2*s+23*d)/s+16*(s+23*d);
        require(16*s<23 && axisCost<70,"axis asymptote");
        arcCost=4/A("0.17")+2*d+(3*s+400*d)*400*400*d;
        require(s+400*d<2 && arcCost<50
            && 153+2*50<400 && 800/sqrt(A(3))<500,"arc");
        require(d+3*400*(2*s+400*d)<4000 && sqrt(A(2))*b<d && A("0.18")-d>A("0.17"),"Euler remainder");
        require(A0+500*d<2 && (A0+500*d)*(1+d)<4 && 1/sq(A("0.17"))<35,"pole");
        eulerCost=exponential(8000*b)*5;
        require(eulerCost<6 && exponential(8000*b)*2<3,"Euler kernel");
    }
    void real(){
        require(17*exponential(1202*16)<sqrt(F) && A("2e5")-A("2e-11")*1000000>A("1e5")
             && (1+4*sqrt(F))*sqrt(F)*10<sq(F),"Green");
        require(rad/eps<1 && (1+L)*sq(F)<power(F,8),"real tube");
        realGain=sq(F)*(6*C*rad/eps+3*sq(C)/L)+24*L*sq(C)*eps;
        require(realGain<A(1)/4 && A("1e28")*L< power(F,8)/2,"fixed point");
        require(A("1e28")+6*sq(C)*power(F,8)*eps<power(F,9)
            && A("1e28")+6*sq(C)*power(F,8)*eps*2<power(F,10),"Gaussian");
        A t("0.002"),lip=6*sq(t)/256;
        require(2*A("5e-6")/sqrt(A(3))+rad<A("1e-5") && 2*power(F,9)*sq(eps)<A("1e-4")
            && A("1e-4")+2*cube(t)/256<A("0.001") && lip<A("1e-5"),"weighted tail");
        require((power(F,8)+1+2*lip*power(F,9))/(1-lip)<power(F,10)
            && 10*power(F,10)<power(F,11) && 20*power(F,11)<power(F,12),"tail change");
        require((cube(t)+3*sq(t)*A("0.01")+cube(t))/256<1 && exponential(16)/2+1<A("1e7"),"tail data");
        A r("2e7");
        require(17*cube(r)+16*(cube(r)+51*sq(r)*A("2e14"))+1<A("1e33"),"strip IBP");
        require(2*A("1e7")*3*sq(A("3e7"))<A("1e24")
                && A("1e35")*power(F,12)<power(F,14),"Volterra");
        require(100*power(F,14)*exponential(16*A("1e24"))<D && 2*D*eps<1,"compact bootstrap");
    }
    void corner(){
        A R=power(D,4),r=R+2*D;
        require(2*eps*T<b && r/sq(T)<1 && 3*35*9<1000 && 35*(6+1)<1000,"tube");
        require(35*8<A("1e4") && 35*3*4*4+2*8/cube(A("0.17"))<A("1e5"),"corner source");
        require(2*(2*A("1e4")+2*A("1e5"))<A("1e6") && 6*1000<A("1e10"),"cap IBP");
        A u=A("1e10")*(D+r/T),l=A("1e10")*(D+u+sq(r/T));
        require(u+l<R,"corner continuation");
    }
    void limiting(A K){
        A a("1e6"),R(100100);
        // A quantitative Laplace integral on the lower ray arg t = -pi/4.
        A h("0.01"),sigma=1000,B=A0+2*sq(h),X("0.004"),rate("0.6");
        require(B<2 && 2*sq(B)/4+cube(B)/(2*(8-sq(h)))<2
             && sq(B)/4+3*sq(B)*sq(h)/(2*(8-sq(h)))<1,"Borel germ");
        require(2/sigma+cube(X)/sq(h)<X && X+A0/sigma<A("0.006"),"Borel ray");
        require(1/sqrt(A(2))-sigma/a>rate && rate*h*a>4
             && A("0.006")*exponential(-rate*h*a)*power(a,4)<1,"Laplace tail");
        require(4*cube(sqrt(A(2)))+1<13 && 12*4+1<50
             && 13+50<100 && 13+50/(a*k)<100,"Laplace norm");
        require(A0+R/sq(a)<2 && cube(A0)<5 && 3*cube(A0)<15,"leading field");
        require(2*(5+2*A(15))/8<20 && 20+24*R/a<100 && 32*100+28*sq(R/a)<100000,"inner box");
        require(A(32)/500+56*R/sq(a)+500*24/a<A(1)/4 && 3*A0+R/sq(a)<7,"inner contraction");
        A a0=cap/8,k5=sqrt(A(24)),nu=pi()*K/2;
        require(a0>a && nu>A("0.9") && nu<1 && k5>4,"relative weight");
        qJ=12/(sq(k)*sq(a0))+12/(k*a0)+24/(k5*(k5-4)*sq(a0));
        A fast=exponential(-4*(cap-a0)+k*cap);
        require(qJ<A("1e-6") && (1+2/a0)/(1-qJ)<2 && fast<A("1e-10")
            && 2*qJ*(nu+fast)+2*fast/a0<A("1e-5"),"jump propagation");
    }
    void inner(){
        require(3*power(D,4)/A("0.18")+10000+200200<power(D,5) && 12*power(F,9)*sq(eps)<1,"terminal");
        A r=2*eps*T/A("0.18");
        require((2+r)/sq(1-r)/A("0.18")<40 && power(D,6)/sqrt(T)<1 && A0+100100/sq(cap)+1/cap<3,"geometry");
        require(3*(2+A0)*100100<A("3e6") && 3*sq(A(3))<30 && 3*2+1<10
            && 40*64+48+3+64<100000 && 2*eps*T<1,"scaled source");
        require(5*4+2*sqrt(A(32))<40 && (4+4*sqrt(A(2)))*100000<A("1e7"),"integration");
        innerGain=108/sqrt(cap)+A("12e6")/sq(cap)+40/cap;
        require(innerGain<A(1)/50 && (40*power(D,5)+A("1e7")/(T*sqrt(T)))/(1-innerGain)<power(D,6),"inner bootstrap");
        require(exponential(k*cap)/power(D,10)<A("1e-10"),"exponential margin");
    }
    void transport(A K){
        A nu=pi()*K/2;
        require(A0+500*b+6*(power(D,4)+2*D)/sq(T)<3
            && (A0+100100/sq(cap)+power(D,6)/(cap*sqrt(T))+T*eps)/(1-eps*T/A("0.18"))<3,"axis quotient");
        require(8-9*sq(eps)>sq(km) && exponential(sq(A("0.61")))<2 && A("0.18")-cap*eps>A("0.17"),"return interval");
        qb=18/km*(A("9e14")*eps+9/cap)+9/sq(km)*(A("9e14")*sq(eps)+9/sq(cap));
        A transfer=24*L*sq(C)*eps/km;
        require(qb<A("1e-6") && transfer<A("1e-6"),"BVP");
        phase=1+4*eps; // exp(2 eps) <= 1+4 eps
        require(9/(k+km)<2 && 2*eps<A("0.1") && phase<A("1.001") && km*A("0.17")/eps>10,"phase");
        require(2/(1+exponential(-20))>A("1.99")
            && (A("1e-5")+A("1e-10"))*phase+4*eps*nu<2*nu/100,"V");
        defect=A("1.99")*A("0.49")-2*(qb+transfer)/(1-qb)*A("0.51");
        require(defect>A("0.5"),"defect");
    }
    void run(const Inputs& v){
        classification();geometry();real();corner();limiting(v.K);inner();transport(v.K);
        std::cout<<"certified 1012 intervals "<<v.leaves<<" leaves 1730 columns 2 branches\n"
                 <<"eps0=10^(-128*10^30) kappa=100000000 profile_error<=10^400000*eps^2 center<=32\n"
                 <<"physical_cap=23.7*eps center_sweep=[1,29.05] period_m*eps<=F^-100\n"
                 <<"axis_cost "<<axisCost.canonical(12)<<"\n"
                 <<"arc_cost "<<arcCost.canonical(12)<<"\n"
                 <<"euler_cost "<<eulerCost.canonical(12)<<"\n"
                 <<"inner_gain "<<innerGain.canonical(12)<<"\n"
                 <<"jump_gain "<<qJ.canonical(14)<<"\n"
                 <<"return_gain_at_eps0 "<<qb.canonical(14)<<"\n"
                 <<"Borel_ray=-pi/4 weighted_L1<0.004 at_sigma=1000\n"
                 <<"scaled_inner_error<1e-10\n"
                 <<"defect_factor_floor "<<defect.canonical(12)<<"\n";
        for(int i=0;i<2;i++){
            std::cout<<"branch "<<i<<" S "<<v.S[i].canonical(30)<<" P "<<v.P[i].canonical(28)
                     <<" K "<<v.K.canonical(28)<<" L0 "<<(pi()*v.P[i]*v.K).canonical(24)<<"\n";
        }
        std::cout<<"PASS serial inequalities\n";
    }
};
int main(){
    try{
        {Precision work(512); Inputs in;Proof p;p.run(in);}
        flint_cleanup_master();return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}

