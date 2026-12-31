// Normalized KN certificates. Every proof comparison uses Arb.
// Ball utilities adapted from the read-only low-frequency code/cover.cpp.
#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <atomic>
#include <algorithm>
#include <iostream>
#include <string>
#include <thread>
#include <vector>
#include <fstream>
#include <cstdio>
#include <cstdlib>
using namespace std;
static slong prec;
struct B {
    arb_t t;
    B(long a=0){arb_init(t);arb_set_si(t,a);}
    B(const B& a){arb_init(t);arb_set(t,a.t);}
    B(B&& a) noexcept{arb_init(t);arb_swap(t,a.t);}
    ~B(){arb_clear(t);}
    B& operator=(B a){arb_swap(t,a.t);return *this;}
    friend B operator+(const B&a,const B&b){B z;arb_add(z.t,a.t,b.t,prec);return z;}
    friend B operator-(const B&a,const B&b){B z;arb_sub(z.t,a.t,b.t,prec);return z;}
    friend B operator-(const B&a){B z;arb_neg(z.t,a.t);return z;}
    friend B operator*(const B&a,const B&b){B z;arb_mul(z.t,a.t,b.t,prec);return z;}
    friend B operator/(const B&a,const B&b){B z;if(!b.positive())abort();arb_div(z.t,a.t,b.t,prec);return z;}
    B ab()const{B z;arb_get_abs_ubound_arf(arb_midref(z.t),t,prec);return z;}
    B low()const{B z;arb_get_lbound_arf(arb_midref(z.t),t,prec);return z;}
    B root()const{B z;if(!positive())abort();arb_sqrt(z.t,t,prec);return z;}
    bool positive()const{return arb_is_finite(t)&&arb_is_positive(t);}
    double down()const{return arf_get_d(arb_midref(low().t),ARF_RND_FLOOR);}
};
B rat(long a,long b){return B(a)/B(b);}
B hull(const B&a,const B&b){B z;arb_union(z.t,a.t,b.t,prec);return z;}
B sq(const B&a){B z;arb_sqr(z.t,a.t,prec);return z;}
B clip(const B&a,const B&b){B z;if(!arb_intersection(z.t,a.t,b.t,prec))abort();return z;}
// Jets with ordinary log derivatives. Only derivatives through order 2 enter.
struct J {
    B v,d,dd;
    J(long a=0):v(a){}
    J(B a,B b=0,B c=0):v(a),d(b),dd(c){}
    friend J operator+(const J&a,const J&b){return J(a.v+b.v,a.d+b.d,a.dd+b.dd);}
    friend J operator-(const J&a,const J&b){return J(a.v-b.v,a.d-b.d,a.dd-b.dd);}
    friend J operator*(const J&a,const J&b){return J(a.v*b.v,a.d*b.v+a.v*b.d,a.dd*b.v+2*a.d*b.d+a.v*b.dd);}
};
constexpr int N=10;
using Margins=array<B,N>;
B gammaB,bump,invL;
struct Box {long a[4],w[4];};
constexpr long U=1L<<26;
// Inputs z=x/(x+2), D=1-q, l=(Dx/T)/z, n=(kappa*x*x/R)/z.
// l,n/z relaxed independently to [0,1]. Outer endpoint p in {0,1}.
Margins test(Box cell,int branch){
    array<B,4> val;
    for(int i=0;i<4;i++)val[i]=hull(rat(cell.a[i],U),rat(cell.a[i]+cell.w[i],U));
    B z=val[0],D=val[1],l=val[2],n=z*val[3],d=1-z,q=1-D;
    B e=8/(3+(9+16*q).root()),w=z*l,h=1-w, Z=2*z-1;
    B r=2*n+(1-z*n)*(1+D)/(1+D*z); // rho/z
    r=clip(r,hull(1,2));
    B rho=z*r, dr=r*(1-rho)+2*n, rhod=z*dr; // dr = dot rho / z
    B dz=z*d,dw=w*h,dl=l*(z-w),ddz=dz*(1-2*z);
    J X(z,dz,ddz),L(l,dl,dl*(z-w)+l*(dz-dw)),W(w,dw,dw*(1-2*w));
    J T=1-X,Y=2*X-1,amp=1+J(gammaB)*W;
    J G=2*T*amp+J(gammaB)*Y*L*(1-W)*(1-J(rat(1,2))*Y)+J(bump)*T*T;
    B F=amp.v,f=Z*F, H0=-gammaB*sq(Z)*w*h/2,H1=bump*z*sq(d),H=H0+H1;
    B t=branch==2?rho-1:B(),dt=branch==2?rhod:B();
    // At p=0,1 use a concave lower envelope for the quadratic in p.
    B a=d+t-rho/2, A=d+t-rho;
    B lag=-(G.dd+(a+A)*G.d+(a*A-dz+dt-rhod/2)*G.v)/2;
    if(branch==2)lag=lag-sq(t)*(G.v.ab()-G.v)/2;
    // c = v0/z. dr and dot r are distinguished.
    B c0=rat(17,4)-2*d+(D-2-2*q*e)*h/4+3*q*sq(h)/4;
    B dc0=2*dz-(D-2-2*q*e)*dw/4-3*q*h*dw/2;
    B rd=dr-d*r, nd=n*(1+z-rho);
    B c=c0+dr/4-z*sq(r)/16;
    B dc=dc0+(rd*(1-rho)-r*rhod+2*nd)/4-(dz*sq(r)+2*z*r*rd)/16;
    B slope=branch==2?z:rho-d;
    B mu=f*slope+H, Jb=mu*(e-1+w)-f*dw;
    B base=mu*c-f*dc+lag;
    B charge=rat(4,3)*(F*slope-gammaB*Z*w*h/2).ab()+F.ab();
    B mixed=4*F.ab()+4*bump*z*d;
    B large=mu-4*gammaB*sq(Z)-(base.ab()+sq(charge)/gammaB+4*bump+2*bump/3+2*Jb.ab())*sq(invL)
           -(2*Jb.ab()+2*mixed)*invL;
    // rho/z in [1,2]. Direct local bounds used for the mid and high regimes.
    B high=z*d*(c.ab()+22*(e-1+w).ab())/4+2*z/3;
    return {large-rat(1,16),B(4)-high,B(10)-c.ab(),B(10)-c0.ab(),B(30)-dc0.ab(),B(8)-G.v.ab(),
            B(2)-(D-2-2*q*e).ab()/4-3*q/4, B(3)-(D-2-2*q*e).ab()/4-3*q/2,
            B(16)-(d*c0+dc0).ab(),B(16)-(2*dz*(1-2*z)-(D-2-2*q*e)*dw*(1-2*w)/4+3*q*(sq(dw)-h*dw*(1-2*w))/2).ab()};
}
struct Row{
    string tree;
    long ok=0,bad=0;
    int depth=0;
    array<double,N> minima;
    Row(){minima.fill(1e8);}
    void walk(Box cell,int branch,int dep){
        auto v=test(cell,branch); int j=0;
        for(;j<N;j++)if(!v[j].positive())break;
        depth=max(depth,dep);
        if(j==N){
            ok++;tree+='A';
            for(int i=0;i<N;i++)minima[i]=min(minima[i],v[i].down());
            return;
        }
        if(dep>=20||bad>=3){
            if(bad==0)fprintf(stderr,"unresolved branch=%d test=%d cell=%ld,%ld,%ld,%ld margin=%.6g\n",branch,j,cell.a[0],cell.a[1],cell.a[2],cell.a[3],v[j].down());
            bad++;tree+='F';return;
        }
        int k=0;long weight[4]={8,1,1,2};
        for(int i=1;i<4;i++)if(cell.w[i]*weight[i]>cell.w[k]*weight[k])k=i;
        tree+='N';cell.w[k]/=2;walk(cell,branch,dep+1);cell.a[k]+=cell.w[k];walk(cell,branch,dep+1);
    }
};
int main(int argc,char**argv){
    if(argc!=3)return 2;
    if(string(argv[1])!="256"&&string(argv[1])!="512")return 2;
    prec=string(argv[1])=="256"?256:512;
    flint_set_num_threads(1);
    gammaB=rat(1,32);bump=2;invL=rat(1,128);
    cout<<"FLINT="<<FLINT_VERSION<<" prec="<<prec<<" std_threads=2 flint_threads="<<flint_get_num_threads()<<endl;
    ofstream out(argv[2]);if(!out)return 3;
    long accepted=0,failed=0,tests=0;
    for(int branch:{0,2}){
        // p=0 outer formula uses the same lower bound as inner.
        int seeds=(branch?16:32)*8*8*8;
        vector<Row> rows(seeds);atomic<int> next{0};
        auto work=[&](){
            for(int i;(i=next++)<seeds;){
                Box cell{};
                for(int j=0;j<4;j++){
                    cell.w[j]=U/(j?8:32);
                    cell.a[j]=cell.w[j]*(j?((i>>(3*(3-j)))&7):((i>>9)+(branch?16:0)));
                }
                rows[i].walk(cell,branch,0);
            }
            flint_cleanup();
        };
        thread helper(work);work();helper.join();
        Row sum;
        for(int i=0;i<seeds;i++){
            const Row&r=rows[i];sum.ok+=r.ok;sum.bad+=r.bad;sum.depth=max(sum.depth,r.depth);
            for(int k=0;k<N;k++)sum.minima[k]=min(sum.minima[k],r.minima[k]);
            out<<branch<<' '<<i<<' '<<r.tree<<'\n';
        }
        long tested=2*(sum.ok+sum.bad)-seeds;
        tests+=tested;accepted+=sum.ok;failed+=sum.bad;
        cout<<"branch="<<branch<<" roots="<<seeds<<" tested="<<tested<<" accepted="<<sum.ok<<" failed="<<sum.bad<<" depth="<<sum.depth<<" margin_down";
        for(double v:sum.minima)printf(" %a",v);
        cout<<endl;
    }
    out.close();
    cout<<"TOTAL tested="<<tests<<" accepted="<<accepted<<" failed="<<failed<<endl;
    return failed||out.fail()?4:0;
}
