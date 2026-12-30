#include <flint/arb.h>
#include <flint/flint.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <utility>

// All inequalities use Arb comparisons, including tests selecting the grid point.
static slong prec;
struct R {
    arb_t v;
    R(long i=0) {arb_init(v); arb_set_si(v,i);}
    R(const R& z){arb_init(v); arb_set(v,z.v);}
    R(R&& z) noexcept {arb_init(v);arb_swap(v,z.v);}
    ~R(){arb_clear(v);}
    R& operator=(R z){arb_swap(v,z.v);return *this;}
    std::string str()const{char* s=arb_get_str(v,13,0);std::string t(s);flint_free(s);return t;}
};
#define OP(name,func) static R name(const R&x,const R&y){R z;func(z.v,x.v,y.v,prec);return z;}
OP(operator+,arb_add)
OP(operator-,arb_sub)
OP(operator*,arb_mul)
OP(operator/,arb_div)
OP(minR,arb_min)
OP(maxR,arb_max)
static R Q(int i,int j){return R(i)/j;}
static R sq(const R& x){return x*x;}
static R absR(const R& x){R z;arb_abs(z.v,x.v);return z;}
static R root(const R& x){R z;arb_sqrt(z.v,x.v,prec);return z;}
static R expR(const R& x){R z;arb_exp(z.v,x.v,prec);return z;}
static R logR(const R& x){R z;arb_log(z.v,x.v,prec);return z;}
static R piR(){R z;arb_const_pi(z.v,prec);return z;}
static bool operator>(const R& x,const R& y){return arb_gt(x.v,y.v);}
static R magR(const R& lo,const R& hi){return maxR(absR(lo),absR(hi));}
[[noreturn]]static void die(const char* s){fprintf(stderr,"FAIL %s\n",s);std::exit(1);}
static void require(bool b,const char* s){if(!b)die(s);}

static constexpr int H=20, J=94, cutoff=22;
struct Geo {
    R a,d,rp,rm,pi,ap,am;
    struct Point{R B,W,sM,c,D0,D2;};
    Point z[J+1];
    explicit Geo(int spin):a(Q(spin,100)),d(root(1-sq(a))),rp(1+d),rm(1-d),pi(piR()),ap(2*pi*rp/d),am(2*pi*rm/d){
        for(int i=1;i<=J;++i){
            R u=d*expR(Q(i,H)),w=sq(d)/u,B=(u-w)/2,r=1+(u+w)/2,D=sq(r)+sq(a);
            z[i]={B,B+2*(u-d)/(u+d),root(D/B),(r-1)/(2*B)-r*B/D,
                  1/sq(B),(sq(u)+sq(w)+(sq(sq(u))+sq(sq(w)))/16)/sq(B)};
        }
    }
};
struct Mat{R a,b,c,d;Mat():a(1),d(1){} Mat(R A,R B,R C,R D):a(A),b(B),c(C),d(D){}
    Mat operator*(const Mat& x)const{return {a*x.a+b*x.c,a*x.b+b*x.d,c*x.a+d*x.c,c*x.b+d*x.d};}
};
struct Side{R A,B,G;};
struct Box{
    // b=a m/n.  qlo, qhi enclose 2 r_+ q/n. pabs bounds |p|/n.
    R t0,t1,b0,b1,qlo,qhi,pabs,K;
};
static R bound(const Geo& geo,const Box& z,const R& n,bool tail){
    const R &d=geo.d,&rp=geo.rp;
    const auto& g=geo.z;
    R v2=1-2*maxR(z.b1*z.t0,z.b1*z.t1);
    R vl=root(v2),vu=root(1-2*minR(z.b0*z.t0,z.b0*z.t1)+sq(geo.a*z.t1));
    R del=sq(d/(2*n));
    R G[J+1];
    int l=0,r=0,L=1;
    for(int i=1;i<J;++i){
        R lo=z.t0*g[i].W+minR(z.qlo/g[i].B,z.qlo/g[i+1].B);
        R hi=z.t1*g[i+1].W+maxR(z.qhi/g[i].B,z.qhi/g[i+1].B);
        G[i]=v2-sq(magR(lo,hi))-del*g[i].D0;
        if(!(G[i]>0))L=i+1;
        if(i+1-L>r-l){l=L;r=i+1;}
    }
    if(r-l<2)return -1;
    Mat T[J+1];R rates[J+1];
    for(int j=l;j<r;++j){
        R k=root(G[j]),x=n*k/H,s,c;
        arb_sinh_cosh(s.v,c.v,x.v,prec);
        T[j]={c,s/k,k*s,c};
        if(tail)rates[j]=k*s/(H*c);
    }
    Side side[2][J+1];
    for(int b=0;b<=1;++b){
        int e=b?r:l,w=b?-1:1;
        R corr=maxR(0,(b?1:-1)*g[e].c)/n;
        Mat P;R rate;
        for(int i=e+w;i>l && i<r;i+=w){
            int j=b?i:i-1;
            P=P*T[j];
            rate=rate+rates[j];
            R margin=P.c-corr*P.a;
            if(margin>0)side[b][i]={g[e].sM/margin,g[e].sM*P.c/(margin*P.d),rate};
        }
    }
    R qmax=magR(z.qlo,z.qhi)/(2*rp),qmin=z.qlo/(2*rp);
    R c0=sq(magR(z.t0*(2-sq(d)/2)-z.b1,z.t1*(2-sq(d)/2)-z.b0))+del;
    R opt=-1;
    for(int i=l+1;i<r;++i){
        const auto& X=side[0][i];const auto& Y=side[1][i];
        if(!(X.A>0 && Y.A>0))continue;
        R A=maxR(X.A,Y.A),B=maxR(X.B,Y.B);
        R alpha=1-2*(z.t1+qmax)*A*B;
        R D;
        if(alpha>0) D=4/alpha;
        else if(qmin>0) D=maxR(4,2*z.t1/qmin);
        else continue;
        R diff=geo.pi*(z.K-(c0*g[i].D0+sq(z.t1)*g[i].D2)/vl);
        if(tail && !(diff+2*minR(X.G,Y.G)>1)) continue;
        R cost=(sq(B)/vl+vu*sq(A))*D*expR((0-diff)*n)/2;
        if(0>opt || opt>cost)opt=cost;
    }
    // Returns a coefficient for max(0,-I_v) <= n*coefficient.
    if(!(opt>0))return -1;
    return opt*(2*qmax+1/(geo.ap*n))*(2*z.pabs+1/(geo.am*n))/2;
}
static void run(int spin){
    Geo geo(spin); const R& rp=geo.rp; const R& rm=geo.rm; const R& pi=geo.pi;
    R all,eq;
    int totalboxes=0;
    for(int ell=6;ell<cutoff;ell++){
        R n=Q(2*ell+1,2),Y=12+3*logR(n/Q(13,2)),sum,even;
        int boxes=0; int scale=ell<10?400:200;
        for(int m=-ell;m<=ell;m++){
            R b=geo.a*m/n;
            for(int j=0;j<18*scale/100;++j){
                R lo=Q(j,scale),hi=Q(j+1,scale),u=2*rm*lo-b,v=2*rm*hi-b;
                if(pi*n*u>Y*geo.d || (0-pi)*n*v>Y*geo.d)continue;
                R K=maxR(4*lo,2*maxR(2*lo-b,b-2*hi)/geo.d);
                Box z{lo,hi,b,b,2*rp*lo-b,2*rp*hi-b,magR(u,v)/(2*rm),K};
                R x=bound(geo,z,n,false);
                if(!(x>0)){fprintf(stderr,"%d %d %d %d\n",spin,ell,m,j);die("finite comparison");}
                R value=x*sq(n)/(scale*16*sq(pi)*rm);
                sum=sum+value*2*(sq(n)*(1+sq(hi))+1);
                if((ell-m)%2==0)even=even+value*(1+n*root(1+sq(hi)));
                ++boxes;
            }
        }
        all=all+sum;eq=eq+even;totalboxes+=boxes;
        printf("low %d %d %d %s %s\n",spin,ell,boxes,sum.str().c_str(),even.str().c_str());fflush(stdout);
    }
    R N=Q(2*cutoff+1,2);
    require(pi*N*Q(24,100)>12+3*logR(N/Q(13,2)),"cap envelope");
    R maxloss;
    for(int j=0;j<36;++j){
        for(int k=-12;k<12;++k){
            R t0=Q(j,200),t1=Q(j+1,200),h0=Q(k,50),h1=Q(k+1,50);
            R b0=2*rm*t0-geo.d*h1,b1=2*rm*t1-geo.d*h0;
            R K=maxR(4*t0,maxR(4*t0+2*h0,0-4*t1-2*h1));
            Box z{t0,t1,b0,b1,geo.d*(4*t0+h0),geo.d*(4*t1+h1),geo.d*magR(h0,h1)/(2*rm),K};
            R x=bound(geo,z,N,true);
            if(!(x>0)){fprintf(stderr,"%d %d %d\n",spin,j,k);die("infinite comparison");}
            maxloss=maxR(x,maxloss);
        }
    }
    R ratio=sq(sq(1+1/N))/expR(1);
    require(1>ratio,"ratio");
    R tail=maxloss*3*sq(sq(N))*Q(18,100)/(16*sq(pi)*rm*(1-ratio));
    printf("tail %d %d %s %s\n",spin,36*24,maxloss.str().c_str(),tail.str().c_str());
    // Both signs of y beyond the inner strip, with a different threshold per degree.
    R n0=Q(13,2),A=geo.am,W=geo.a/(2*rm)+12/(n0*A);
    require(W*n0/40>1/A,"frequency envelope");
    R factor=4*(2/(expR(24)-1))*Q(535,1000)/(16*sq(pi)*rm*sq(A));
    R outside=factor*2*(1+sq(W)+1/sq(n0))*(12+Q(27,4)*n0)*n0*sq(n0);
    R equator=factor*(1/n0+root(1+sq(W)))*(12+Q(13,3)*n0)*sq(n0);
    printf("outer %d %s %s\n",spin,outside.str().c_str(),equator.str().c_str());
    all=all+tail+outside;eq=eq+tail+equator;
    printf("total %d %d %s %s\n",spin,totalboxes,all.str().c_str(),eq.str().c_str());
    R limitAll=spin==90?R(102000):spin==95?R(4100):R(43);
    R limitEq=spin==90?R(55000):spin==95?R(2900):R(25);
    require(limitAll>all*1000000*1000000 && limitEq>eq*1000000*10000000,"rounded charges");
}
int main(int argc,char** argv){
    if(argc!=2)die("precision");
    prec=std::stoi(argv[1]);require(prec==384||prec==512,"precision");
    printf("bits %ld flint %s\n",prec,flint_version);
    for(int spin:{90,95,99})run(spin);
    flint_cleanup();
}
