// Independent, factored interval cover of the LEADING potential assertion.
// Dyadic endpoints throughout. Widths only choose the next split.
#include "balls.hpp"
struct Range{long lo,hi;};
using Cell=array<Range,3>;
struct Count{long ok=0,out=0,split=0,bad=0;int depth=0;};
static constexpr int L=38;
static constexpr long W=1L<<L;
B ball(Range x){return box(dyad(x.lo,L),dyad(x.hi,L));}
int test(const Cell& b){
    B R=ball(b[0]),A=ball(b[1]),t=ball(b[2]),Ri=1/R;
    B q=(R*(3-R)-A*(1+Ri))/2,J=(R*(3-R)+A*(1-Ri))/2;
    if(q.neg() || (100*J-99).pos())return -1;
    B t2=t*t, D=1-2*t+J*t2;
    if(D.neg())return -1;
    B S=1+A*t2, inv=1/S,R2=R*R, k=R2-2*(R2+A)/(R-1);
    B N=1+2*R*t+k*t2,V=1+(R-3)*t-A*Ri*t2;
    if(!N.pos()||!V.pos())return 0;
    B E=D*inv, M=2*R*(R2+A)/(R-1);
    B S1=2*A*t,D1=2*(J*t-1),E1=(D1-E*S1)*inv,E2=(2*J-2*E*A-2*E1*S1)*inv;
    B l=S1*inv, m=(R+k*t)/N, f=-2*l-m;
    B fp=-4*A*inv+2*l*l-k/N+2*m*m;
    B V1=R-3-2*A*Ri*t,V2=-2*A*Ri;
    B z=E*V, z1=E1*V+E*V1, z2=E2*V+2*E1*V1+E*V2;
    B p=z1+z*f, pp=z2+2*z1*f+z*(f*f+fp);
    B H=3*z+t*p, T=(4*E+t*E1)*H+t*E*(4*p+t*pp);
    B lin=1-R*t;
    B pos=8*lin*lin*N*V*inv*inv-M*t2*T;
    return pos.pos()?1:0;
}
void cover(Cell b,int depth,Count& c){
    c.depth=max(c.depth,depth);
    int status=test(b);
    if(status>0){c.ok++;return;}
    if(status<0){c.out++;return;}
    int k=0;long wide=0;
    for(int i=0;i<3;i++){long v=(b[i].hi-b[i].lo)*(i==2?4:i==0?2:1);if(v>wide){wide=v;k=i;}}
    if(depth>=72 || b[k].hi-b[k].lo<2){c.bad++;return;}
    long mid=(b[k].lo+b[k].hi)/2;Cell b1=b;b1[k].hi=mid;b[k].lo=mid;
    c.split++;cover(b1,depth+1,c);cover(b,depth+1,c);
}
int main(int argc,char**argv){
    prec=argc>1?stoi(argv[1]):256;
    Count c[2];auto work=[&](int j){
        for(int i=j;i<16;i+=2)
            cover({Range{2*W+i*(W/16),2*W+(i+1)*(W/16)},Range{0,W},Range{0,W}},0,c[j]);
        flint_cleanup();
    };
    thread worker(work,1);work(0);worker.join();
    long a=c[0].ok+c[1].ok,b=c[0].out+c[1].out,s=c[0].split+c[1].split,f=c[0].bad+c[1].bad;
    cout<<"Leading cover prec="<<prec<<" roots=16 certified="<<a<<" outside="<<b<<" split="<<s
        <<" failed="<<f<<" maxDepth="<<max(c[0].depth,c[1].depth)<<endl;
    require(f==0 && a+b==16+s && a>0,"cover incomplete");
    return 0;
}
