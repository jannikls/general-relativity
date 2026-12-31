#include "balls.hpp"
long leaves=0;
int maxdepth=0;
void boxes(const B& x0,const B& x1,const B& p0,const B& p1,int depth){
    const B x=span(x0,x1),p=span(p0,p1),K=B(1331)/1536;
    if(depth>maxdepth)maxdepth=depth;
    const B u=K*sq(x-1)/(x*x*x),d=2*K*(x-1)/(x*x*x);
    if(u<B(13)/100 && d<B(26)/100){
        const B k=root(1-2*u),w=u/(1-2*u);
        Jet W(w,(d-u)/sq(1-2*u)),U(u,d-u),D(d,2*K*(3-2*x)/(x*x*x));
        Jet P(p,2*(1-w)*p), A(k,(u-d)/k);
        Jet b=D*(1+4*W)-6*W*U;
        Jet n=2*W-P-b;
        bool good=n.v<0;
        if(!good && p+w>0){
            Jet f=A*(1-W)*n/((P+W)*(1+(P+b)/8));
            B t=2*k*(1-w)*w/(p+w),R=2*d*w*(3/(p+w)+(1-w)*(p-w)/sq(p+w));
            B test=4+R+d*(t-f.v)*(t+w*f.v/4)-(1+p/4)*sq(f.v)+k*((3-w)*f.v+f.g);
            good=test>B(1)/2 && f.v*(1+p)<2;
        }
        if(good){++leaves;return;}
    }
    if(depth>=36){
        std::fprintf(stderr,"unresolved box x=%.12g p=%.12g\n",arf_get_d(arb_midref(x.t),ARF_RND_NEAR),arf_get_d(arb_midref(p.t),ARF_RND_NEAR));
        check(false,"real matching cone");
    }
    if(x1-x0>6*(p1-p0)){
        B m=(x0+x1)/2;boxes(x0,m,p0,p1,depth+1);boxes(m,x1,p0,p1,depth+1);
    }else{
        B m=(p0+p1)/2;boxes(x0,x1,p0,m,depth+1);boxes(x0,x1,m,p1,depth+1);
    }
}
// Exclude a maximizer on [4,5]. Dot = d/d(log r), at fixed Lambda.
void outer_slope(){
    const B K=B(1331)/1536;
    constexpr int n=8192;
    for(int i=0;i<n;++i){
        B x=span(4+B(i)/n,4+B(i+1)/n);
        B u=K*sq(x-1)/(x*x*x),d=2*K*(x-1)/(x*x*x),w=u/(1-2*u);
        Jet W(w,(d-u)/sq(1-2*u)),U(u,d-u),D(d,2*K*(3-2*x)/(x*x*x));
        Jet b=D*(1+4*W)-6*W*U,c=D*(1+2*W-W*W/2)-6*W*U;
        Jet L=b+c+4*W;
        check(c.v<0 && (b.v<0 || ((b*c).g>0 && L.g+2*(1-w)*L.v>0)),"exterior local slope");
    }
    std::printf("No maximizing radius on [4,5]: %d radial cells PASS\n",n);
}
void matching(const B& s){
    B K=B(1331)/1536, w=B(18)/100, d=B(26)/100, u=B(13)/100;
    check(4*K/27<u && 8*K/27<d && u/(1-2*u)<w,"global profile");
    B a5=root(1-2*K*sq(1-B(1)/5)/5);
    check(sq(sq(a5))*a5>5*sq(sq(B(3)/5))*B(3)/5 &&
          B(3)/5*s*root(B(1)/6)*3/11>B(1)/1000,"lapse and rate floor");
    check(6*u<1 && 1-u*w/2>6*u && 4*K/27<B(13)/100 &&
          sq(B(13)/100)*w*w*w/32<B(9)/1000000,"T constant bound");
    check(2+w/2<3 && 3*d<1 && 3*w<1 && 8*d<4 &&
          4-12*u-2*d>B(18)/10,"profile slack");
    boxes(B(3)/2,5,0,1,0);
    std::printf("Real matching active branch: %ld leaves depth <= %d; lower-left > 1/2, (1+p) f < 2\n",leaves,maxdepth);
    std::puts("Real positive regular/decaying cone test PASS");
}
// Lower bound for the dimensionless resonant root from the rational sign test.
int main(){
    std::printf("FLINT %s  Arb bits %ld\n",flint_version,prec);
    B s=B(18)/1000, z=s*s;
    check((z+B(3)/16)*(z-B(1)/128)+4*z<0,"resonant lower bound");
    outer_slope();
    matching(s);
    flint_cleanup();
    return 0;
}
