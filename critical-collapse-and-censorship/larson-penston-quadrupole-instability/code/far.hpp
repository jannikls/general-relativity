#pragma once
#include "core.hpp"
namespace far {
using namespace collapse;
struct Jet{
    A x,t,r;
    Jet(A a,A b=0,A c=0):x(a),t(b),r(c){}
    Jet(long a=0):x(a){}
    friend Jet operator+(Jet a,Jet b){return {a.x+b.x,a.t+b.t,a.r+b.r};}
    friend Jet operator-(Jet a){return {-a.x,-a.t,-a.r};}
    friend Jet operator-(Jet a,Jet b){return a+(-b);}
    friend Jet operator*(Jet a,Jet b){return {a.x*b.x,a.t*b.x+a.x*b.t,a.r*b.x+a.x*b.r};}
    friend Jet operator/(Jet a,Jet b){A h=a.x/b.x;return {h,(a.t-h*b.t)/b.x,(a.r-h*b.r)/b.x};}
};
template<class B> auto gen(B a,B d,B u,B x,B s){
    auto R=generator(a,d,u,x,s);
    B b= B(353)/1000;
    for(int j=0;j<5;j++)R[1][j]=R[1][j]+b*R[0][j];
    for(auto &r:R)r[0]=r[0]-b*r[1];
    B q=u*x,g=1+q,F=(1+q*a)/g,H=(1+q*a)/(1-a),h=u*d;
    B m=u*(2*F-g*d/(1-a))/(1-u),N0=2*F+m,n=u*N0;
    R[3][0]=-4*q*N0*n-4*h+12*h*H+4*(m-a)*(a+s*(1-a)-b+n);
    return R;
}
void check(){
    const int ix[]={0,1,2,4};
    Row r={rat(500),rat(500),rat(900),0,rat(500)};
    A W=span(-1,1,1),S=span(351,354);
    A ha=rat(32),hd=rat(120),hu=rat(26,100000);
    array<A,15> bad;for(auto&f:bad)f=-99;
    auto put=[&](int i,A x){require(x.finite(),"finite test");if(upper(x)>bad[i])bad[i]=upper(x);};
    for(int j=0;j<32;j++)for(int k=0;k<64;k++){
        A z0=part(0,1,j,32),q2=z0*z0;
        Row dh={rat(40)*q2,rat(76)*z0,0,0,rat(85)*z0};
        Row h={rat(3)+dh[0]/2,rat(4)+dh[1],rat(133),0,rat(3)+dh[4]};
        Row dp={rat(1500)*z0,rat(2900)*z0,rat(2700)*z0,0,rat(1300)*z0};
        Row p={rat(880)+dp[0],rat(1080)+dp[1],rat(2300)+dp[2],0,rat(440)+dp[4]};
        A a0=span(-56,-46)*z0,x0=part(0,1,k,64),u0=q2/4096,d0=span(7,12,1);
        Jet a(a0,W*ha),d(d0,W*hd),u(u0,W*hu),x(x0,W),s(S,0,1);
        Jet q=u*x,g=1+q,F=(1+q*a)/g,m=u*(2*F-g*d/(1-a))/(1-u),N0=2*F+m;
        Jet L=1-a+m-q*N0;
        Jet dd=d*(-2*q*a*(1+2*F)-(g+2*q*a)*m);
        Jet t=1-x;

        auto B=gen(a,d,u,x,s);
        auto C=gen(Acb(a0),Acb(d0),Acb(u0),Acb(x0),Acb(S,W*rat(2)));
        // real sensitivities of the background flow divided by 4096 exp(2 tau)
        put(0,abs((t*(m-q*a*a*N0)/L).t)+abs(a0)-(2+t.x)*ha);
        put(1,abs((t*dd/L).t)-2*hd);
        put(2,2*u0-(2+2*t.x)*hu);
        A z=C[3][3].re();
        for(int i:ix)z=z-h[i]*abs(C[i][3]);
        for(int i:ix){
            A g0=(C[i][i].re()-z)*h[i]+abs(C[3][i]);
            for(int l:ix)if(l!=i)g0=g0+h[l]*abs(C[l][i]);
            put(3+(i==4?3:i),g0-dh[i]*t.x*L.x);
        }
        for(auto&line:B)for(auto&b:line)b=b/L;
        for(int type=0;type<2;type++){
            auto &w=type?r:p;
            auto dot=[&](Jet b){return abs(type?b.r:b.t);};
            A gain=B[3][3].x-(type?A(0):A(2)),rhs=dot(B[3][3]);
            for(int l:ix){
                gain=gain-h[l]*abs(B[l][3].x);
                rhs=rhs+w[l]*abs(B[l][3].x)+h[l]*dot(B[l][3]);
            }
            for(int i:ix){
                A e=(B[i][i].x-gain)*w[i]+dot(B[3][i])+h[i]*rhs;
                for(int l:ix){
                    if(i!=l)e=e+w[l]*abs(B[l][i].x);
                    e=e+h[l]*dot(B[l][i]);
                }
                put((type?11:7)+(i==4?3:i),type?e:e-dp[i]*t.x);
            }
        }
    }
    for(int i=0;i<15;i++){
        cout<<"inequality "<<i<<" "<<bad[i].canonical(8)<<endl;
        require(bad[i]<0,"cone inequality");
    }
    cout<<"barrier 32 64 complex sensitivity"<<endl;
}
}
