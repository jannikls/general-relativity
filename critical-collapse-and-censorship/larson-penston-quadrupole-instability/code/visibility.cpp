#include "core.hpp"
using namespace collapse;
namespace collapse {
W rhs(E q,E w,E V0,E d){
    E g=1+q,a=w*V0,F=(1+q*a)/g;
    E M=(2*F-g*d/(1-a))/(1-w*w),Z=2*F+w*w*M;
    E L=1-a+w*w*M-q*Z;
    return {-L,M-q*V0*V0*Z,d*(-2*q*V0*(1+2*F)-(g+2*q*a)*w*M)};
}
W patch(T q,V init,A h){
    tape.clear();
    E w(init[0]),v(init[1]),d(init[2]),x(0);
    x[1]=h;
    W Y={w,v,d},R=rhs(q,w,v,d);
    for(auto &r:R)r=x*r;
    for(int i=1;i<N;i++){
        step(0,i-1);step(0,i);
        for(int j=0;j<3;j++)Y[j][i]=R[j][i]/i;
    }
    step(0,N-1);enclose(0,Y,R);
    return Y;
}
T hor(E y,A t){
    T a;
    for(int i=N-1;i>=0;i--)a=a*t+y[i];
    a.widen(y.node().tail);return a;
}
V start(T q,V p){
    Chart b=inner(1,q,p[1]);solve_bg(b);
    return {1/sqrt(A(3)),b.a.val()*sqrt(A(3)),3*b.h.val()};
}

array<A,3> field(A q,A w,A v,A d){
    A g=1+q,a=w*v,F=(1+q*a)/g;
    A M=(2*F-g*d/(1-a))/(1-w*w),Z=2*F+w*w*M;
    A L=1-a+w*w*M-q*Z;
    return {-L,M-q*v*v*Z,d*(-2*q*v*(1+2*F)-(g+2*q*a)*w*M)};
}
A acc(A q,A w,A v,A d){
    auto f=field(q,w,v,d);
    A g=1+q,a=w*v,F=(1+q*a)/g;
    A M=(2*F-g*d/(1-a))/(1-w*w);
    A da=w*f[1]+v*f[0],df=q*da/g;
    A dm=(2*df-g*(f[2]+d*da/(1-a))/(1-a)+2*w*f[0]*M)/(1-w*w);
    return da+2*q*df-(1-q)*(2*w*f[0]*M+w*w*dm);
}
A slice(const T&y,A t){
    A a; for(int i=D-1;i>=0;i--)a=a*t+y.get(i);
    return inflate(a,y.norm(D));
}
void check(const W&Y,T q,int id,int i){
    for(int j=0;j<16;j++){
        A t=part(0,1,j,16);
        T x=hor(Y[0],t),b=hor(Y[1],t),f=hor(Y[2],t);
        for(int k=0;k<8;k++){
            A r=part(-rat(500),rat(500),k,8);
            A w=slice(x,r),v=slice(b,r),d=slice(f,r),Q=slice(q,r),a=v*w;
            A p=field(Q,w,v,d)[0];
            auto test=[&](bool ok,const char* name){
                if(ok)return;
                cerr<<id<<" "<<i<<" "<<j<<" "<<k<<" w="<<w.str()<<" v="<<v.str()<<" p="<<p.str()<<" a="<<a.str()<<" acc="<<acc(Q,w,v,d).str()<<endl;
                throw runtime_error(name);
            };
            test(abs(w)<1&&a<1&&v<0&&d>0&&1+Q*(2*d*(1+Q*a)/(1-a)-v*v)>0,"regular exterior");
            if(i<30)test(p<0,"before");
            if(i>=34)test(p>0,"after");
            if(i<34){
                test(Q*v*v<1,"untrapped");
                if(!(w>0))test(p+2*(1-a)>0,"affine");
            }
            if(i>=30&&i<34){
                test(w<0 && acc(Q,w,v,d)>1,"convex");
                // subtract the affine polynomial before applying Cauchy
                A slope=inflate(x.get(1),2*x.norm(2))/q.get(1);
                test(slope>0&&slope<4,"minimum derivative");
            }
        }
    }
}
void run(int id){
    Precision bits(320);
    disk=true;
    bool fold=id==-1;
    A q0("0.010485125355808154923292571600749963167234116615537801365");
    T q=fold?q0:rat(265+530*id,1000000);
    if(!fold)q.set(1,rat(530,1000000));
    V p=background(q,fold?0:12,fold?246:126);
    auto y=start(q,p);
    if(!fold){
        Chart b=inner(0,q,p[0]);solve_bg(b);geometry(b);
        b=inner(1,q,p[1]);solve_bg(b);geometry(b);
    }
    N=fold?62:36;
    A h=rat(1,50);
    for(int i=0;i<(fold?32:id==19?37:34);i++){
        auto Y=patch(q,y,h);
        for(int j=0;j<3;j++)y[j]=Y[j].val();
        if(!fold){check(Y,q,id,i);continue;}
        if(i==31){
            A tau("0.636488849576877861200966082699932011143374687876622725080775");
            A t=tau/h-i;
            auto w=hor(Y[0],t).get(),v=hor(Y[1],t).get(),d=hor(Y[2],t).get();
            auto der=field(q0,w,v,d)[0];
            require(abs(t)<1&&abs(w+sqrt(q0))<A("1e-42")&&abs(der)<A("1e-41"),"fold data");
            cout<<"fold "<<q0.canonical(52)<<" "<<tau.canonical(52)<<" "<<w.canonical(42)<<" "<<v.canonical(39)<<" "<<d.canonical(39)<<" "<<der.canonical(42);
            for(auto&u:p)cout<<" "<<u.get().canonical(42);
            cout<<endl;
        }
    }
    if(fold)return;
    if(id==19){
        require(slice(y[1],span(260,501))<-10,"trapped");
    }
    cout<<"pressure "<<id<<" "<<530*id<<" "<<530*(id+1)<<" regular convex dq";
    for(auto&u:p){
        for(int j=0;j<D;j++)cout<<" "<<u.get(j).canonical(34);
        cout<<" "<<u.norm(D).canonical(34);
    }
    cout<<endl;
}
}
int main(int argc,char**argv){
    try{
        for(int i=1;i<argc;i++)run(stoi(argv[i]));
        tape.clear();tape.shrink_to_fit();flint_cleanup_master();
    }catch(const exception&e){cerr<<e.what()<<endl;return 1;}
}
