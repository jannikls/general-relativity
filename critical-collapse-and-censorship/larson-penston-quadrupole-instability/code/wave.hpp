#pragma once
#include "core.hpp"
#include <cmath>
#include <cfloat>
#include <cfenv>
#include <fstream>
#include <sstream>
namespace wave {
using A=collapse::A;
using F=long double;
static_assert(LDBL_MANT_DIG==64 && FLT_RADIX==2);
constexpr int K=9,B=6;
constexpr F tiny=1e-300L;
F up(F a){return a*1.000000000001L+tiny;}
F high(A x){return arf_get_d(arb_midref(upper(x).v),ARF_RND_CEIL);}
struct T{
    F c[B][K+1]{},e=0;
    T()=default;
    T(F x){c[0][0]=x;}
    T(A x){
        double t=arf_get_d(arb_midref(x.v),ARF_RND_NEAR);
        A z;arb_set_d(z.v,t);
        double v=arf_get_d(arb_midref((x-z).v),ARF_RND_NEAR);
        c[0][0]=F(t)+v;
        A u;arb_set_d(u.v,v);
        e=up(high(abs(x-z-u))+1e-19L*abs(c[0][0]));
    }
    F mid()const{return c[0][0];}
    F norm(int j=0)const{
        F n=e;
        for(int i=0;i<B;i++)for(int k=i?0:j;k<=K;k++)n+=abs(c[i][k]);
        return up(n);
    }
    bool nz()const{
        if(e)return true;
        for(auto&r:c)for(F t:r)if(t)return true;
        return false;
    }
    void widen(F t){e=up(e+t);}
    F gap()const{return (abs(mid())-norm(1))*(1-1e-15L)-tiny;}
    friend T operator+(const T&a,const T&b){
        T t;
        F n=0;
        for(int i=0;i<B;i++)for(int j=0;j<=K;j++){
            t.c[i][j]=a.c[i][j]+b.c[i][j];n+=abs(t.c[i][j]);
        }
        t.e=up(a.e+b.e+1e-19L*n);return t;
    }
    friend T operator-(T a){
        for(auto&r:a.c)for(F &t:r)t=-t;
        return a;
    }
    friend T operator-(const T&a,const T&b){return a+(-b);}
    friend T operator*(const T&a,const T&b){
        T t;
        F loss=0,x=0,y=0;
        F suffix[B][K+2]{};
        for(int i=0;i<B;i++)for(int j=K;j>=0;j--){
            suffix[i][j]=suffix[i][j+1]+abs(b.c[i][j]);
            y+=abs(b.c[i][j]);
        }
        for(int i=0;i<B;i++)for(int j=0;j<=K;j++){
            F z=a.c[i][j];if(!z)continue;
            x+=abs(z);
            for(int k=0;k<B;k++){
                if(i+k>=B){loss+=abs(z)*suffix[k][0];continue;}
                loss+=abs(z)*suffix[k][K+1-j];
                for(int l=0;l<=K-j;l++)t.c[i+k][l+j]+=z*b.c[k][l];
            }
        }
        t.e=up(loss+x*b.e+a.e*(y+b.e)+4e-18L*x*y);
        return t;
    }
    friend T operator/(const T&a,int m){
        require(m>0,"order");T t;
        for(int i=0;i<B;i++)for(int j=0;j<=K;j++)t.c[i][j]=a.c[i][j]/m;
        t.e=up(a.e/m+1e-19L*t.norm());return t;
    }
    friend T operator/(const T&a,const T&b){
        F gap=b.gap();if(!(gap>1e-80L)){cerr<<"div "<<b.mid()<<" "<<b.norm(1)<<endl;throw runtime_error("denominator");}
        T t;
        for(int i=0;i<B;i++)for(int j=0;j<=K;j++){
            F v=a.c[i][j];
            for(int k=0;k<=i;k++)for(int l=0;l<=j;l++)if(k+l)v-=b.c[k][l]*t.c[i-k][j-l];
            t.c[i][j]=v/b.mid();
        }
        t.e=up((a-b*t).norm()/gap);
        return t;
    }
};
T root(T x){
    T a(sqrt(x.mid()));
    for(int i=0;i<5;i++){a=(a+x/a)/2;a.e=0;}
    require(x.mid()>0 && x.gap()>0 && a.mid()>0 && a.gap()>0,"root");
    a.widen((x-a*a).norm()/a.gap());return a;
}
using V=vector<T>;
struct Node{
    int a,b; char op;
    V c;
    F size,tail,loss;
};
thread_local vector<Node> tape;
thread_local int N=64;
struct E{
    int i;
    Node& node()const{return tape.at(i);}
    T& operator[](int j)const{return node().c.at(j);}
    E(char op,int a,int b):i(tape.size()){tape.push_back({a,b,op,V(N),0,0,0});}
    E(const T&x):E('c',0,0){(*this)[0]=x;}
    E(long x):E(T(x)){}
    friend E operator+(E a,E b){return E('+',a.i,b.i);}
    friend E operator-(E a,E b){return E('-',a.i,b.i);}
    [[maybe_unused]] friend E operator-(E a){return E(0)-a;}
    friend E operator*(E a,E b){return E('*',a.i,b.i);}
    friend E operator/(E a,E b){return E('/',a.i,b.i);}
    T val(int sign=1)const{
        T y;for(int j=N-1;j>=0;j--)y=(*this)[j]+(sign>0?y:-y);
        y.widen(node().tail);return y;
    }
};
using W=vector<E>;
void step(int first,int j){
    for(int k=first;k<int(tape.size());k++){
        auto &o=tape[k];if(o.op=='c')continue;
        auto &a=tape[o.a].c,&b=tape[o.b].c;T r;
        if(o.op=='+')r=a[j]+b[j];
        if(o.op=='-')r=a[j]-b[j];
        if(o.op=='*'){
            for(int i=0;i<=j;i++)if(a[i].nz()&&b[j-i].nz())r=r+a[i]*b[j-i];
        }
        if(o.op=='/'){
            r=a[j];for(int i=1;i<=j;i++)if(b[i].nz()&&o.c[j-i].nz())r=r-b[i]*o.c[j-i];r=r/b[0];
        }
        o.c[j]=std::move(r);
    }
}
F discarded(const Node&a,const Node&b){
    F e=0,s=0;
    for(int i=1;i<N;i++){s=s+b.c[N-i].norm();e=e+s*a.c[i].norm();}
    return up(e);
}
void tails(int first,bool init){
    for(int k=first;k<int(tape.size());k++){
        auto &o=tape[k],&a=tape[o.a],&b=tape[o.b];
        if(init){F s=0;for(auto&c:o.c)s=s+c.norm();o.size=up(s);}
        if(o.op=='c')continue;
        F r=0;
        if(o.op=='+'||o.op=='-')r=a.tail+b.tail;
        if(o.op=='*'){if(init)o.loss=discarded(a,b);r=(a.size+a.tail)*b.tail+a.tail*b.size+o.loss;}
        if(o.op=='/'){
            F d=b.c[0].gap()-up(b.size-b.c[0].norm()+b.tail+1e-14L*b.size)-tiny;
            if(!(d>0)){cerr<<"first "<<first<<" b "<<o.b<<" k "<<k<<" "<<b.size<<" "<<b.c[0].mid()<<" "<<b.tail<<endl;throw runtime_error("den");}
            if(init){o.loss=discarded(b,o);}
            r=(a.tail+b.tail*o.size+o.loss)/d;
        }
        o.tail=up(r);
    }
}
struct Chart{
    int kind; // 0 centre, 1 sound, 2 ordinary
    E q,x,z,f,a,n,g,l,da,h,m,H,B,J,G;
    
    W Y,R;
    Chart(int k,T Q,T u,T v,T scale,T base):kind(k),q(Q),x(0),z(0),f(0),a(u),n(v),g(1+q),l(0),da(0),h(0),m(0),H(0),B(0),J(0),G(0){
        x[1]=scale;
        z=k==0?E(base)*x/(1-x):E(base)*(1+x)/(1-x);
        E F=(1+q*a)/g;
        E density=n;
        
        E Z=z*n;
        m=Z-2*F;
        if(k>=2){m=(2*F-g*density/(1-a))/(z-1);Z=2*F+m;n=Z/z;}
        l=1-a+m-q*Z;
        B=2*F-(z-1)*n;
        h=(1-a)*B/g; H=(1+q*a)/(1-a);
        E U=(1+3*q)*a+2;
        da=(1-a)*((1+a*q)*Z-U/g);
        G=(n+2)*U+Z*(2*q-8-(13*q+3)*a+n*(q*q-q-2-a*q*g)+Z*(a*q*g-3*q*q+q+4));
        // x d/dx = f D
        f=k==0?1/(2*(1-x)*l):x/((1-x*x)*l);
        J=k==1?-1/(2*(1+x)*l):f/(1-z);
        Y={a,n};R={f*da,J*G/g};
        if(k>=2){
            Y={a,density};
            da=m-a*l-q*a*a*Z;
            h=density/z;
            R={f*da,f*density*(-2*q*a*(1+2*F)-(g+2*q*a)*m)};
        }
    }
};
void enclose(int first,W Y,W R){
    for(int it=0;it<50;it++){
        tails(first,it==0);
        bool ok=true;
        for(size_t j=0;j<Y.size();j++){
            F need=R[j].node().tail/N;
            auto &t=Y[j].node().tail;
            if(!(up(need)<t)){ok=false;t=up(need*1.2L+1e-64L);}
        }
        if(ok)return;
    }
    for(E y:Y)cerr<<"tail "<<y.node().tail<<endl;
    throw runtime_error("tail");
}
void solve_bg(Chart&b){
    step(0,0);
    T j00,j10,j11;
    auto q=b.q[0],a=b.a[0],n=b.n[0],g=1+q,l=b.l[0];
    if(b.kind==0){j00=-(1-a)*(1+3*q)/(2*g);j10=(n+2)*(1+3*q)/(2*g);}
    if(b.kind==1){
        j10=-((3*q+1)-(5*q+1)*n)/(g*l);
        j11=-(2*(1-q*q)*n+q-3-(5*q+1)*a)/(g*l);
    }
    for(int i=1;i<N;i++){
        step(0,i);
        b.a[i]=b.R[0][i]/(i-j00);
        b.Y[1][i]=(b.R[1][i]+j10*b.a[i])/(i-j11);
        step(0,i);
    }
    enclose(0,b.Y,b.R);
}
Chart inner(int k,T q,T p){
    tape.clear();
    T a=k?p:-2/(1+3*q);
    T B=q-3-(5*q+1)*a,C=(3*q+1)*a+2;
    T n=k?(root(B*B-4*(1-q*q)*C)-B)/(2*(1-q*q)):p;
    return Chart(k,q,a,n,k?T(1)/4:T(1)/4,k?T(1):T(1)/2);
}
using Mat=vector<V>;
using Grid=vector<W>;
Grid matrix(Chart&c,T rate){
    int first=tape.size();
    E t=c.z,l=c.l,q=c.q,g=c.g,a=c.a,m=c.m,n=c.n,h=c.h,H=c.H,da=c.da;
    E dN(0);
    if(c.kind==1){
        // z G/(g(1-z)) = -(1+x)G/(2gx)
        for(int i=0;i<N-1;i++)dN[i]=c.G[i+1]/c.x[1];
        dN.node().tail=up(c.G.node().tail/c.x[1].gap());
        dN[N-1].widen(dN.node().tail);
        dN=2*l*t*n-(1+c.x)*dN/(2*g);
    }else if(c.kind>=2){
        E den=c.Y[1],F0=(1+q*a)/g;
        E dd=den*(-2*q*a*(1+2*F0)-(g+2*q*a)*m);
        dN=2*q*da/g+(2*q*da/g-g*(dd+den*da/(1-a))/(1-a)-2*l*t*m)/(t-1);
    }else dN=2*l*t*n+t*c.G/(g*(1-t));
    E s(rate),xi=q*t,Zn=t*n,W2=2*h*H-a*a,Z=1+xi*W2,b=s*(1-a),w=q*a*Zn-1,v=l+a*(q*Zn-1);
    E mpnd=-2*q*da/g+(l+w)*m-q*a*(q*Zn-1)*Zn+(1-q)*dN;
    E ef=-2*(2*q*Zn*n+2*h-6*h*H-2*a*(m-a));
    E ek=6*Z+2*xi*a*(2*m+a)-4*xi*h-2*t*W2;
    E r=4*a+q*(m+2*a),d=b*(b+v)-s*da,e=2*b+v;
    E u2=(2+s)*l-s,u4=(4+s)*l-s,u3=(3+s)*l-s;
    W sp={-2*n,0,-2*n*xi,-1,-b-2*m};
    W sk={t*r*b+ek,t*r-Zn-2,g*xi*t*a*b+ek*xi-2*t*Z*g,g*xi*t*a-t*(1-q),2*t*(-m*(1-q)+(q*Zn+1)*a*g)};
    W sc={ef+4*(m-a)*b,4*(m-a),ef*xi+4*Z+3*xi*m*b,3*xi*m-5*q*Zn+2,-2*(2*q*Zn*m-2*(m-a)+mpnd)};
    E f=c.f,J=c.J;
    E wave=c.kind==3?-1/(2*(1+c.x)*l):f/(1-xi);
    for(int j=0;j<5;j++){
        sk[j]=J*(sk[j]+2*xi*a*sp[j]);
        sc[j]=wave*(sc[j]-2*(m-a)*sp[j]);
    }
    sk[0]=sk[0]+J*t*d;sk[1]=sk[1]+J*(t*e-w)-f*u2;
    sc[2]=sc[2]+wave*xi*d;sc[3]=sc[3]+wave*(xi*e-w)-f*u4;
    sp[4]=sp[4]-u3;for(auto& i:sp)i=f*i;
    Grid R={{-f*u2,f+0,0,0,0},sk,{0,0,-f*u4,f+0,0},sc,sp};
    for(int i=0;i<N;i++)step(first,i);
    tails(first,true);
    return R;
}
V mv(const Grid&R,const Mat&y,int j){
    V t(5);
    for(int i=0;i<5;i++)for(int k=0;k<5;k++)for(int h=1;h<=j;h++){
        const auto &a=R[i][k][h],&b=y[j-h][k];if(a.nz()&&b.nz())t[i]=t[i]+a*b;
    }
    return t;
}
V flow(Chart&c,const Grid&R,V y0,int sign,bool adj=false){
    Mat y(N,V(5));y[0]=y0;
    for(int j=1;j<N;j++){
        V t=mv(R,y,j);
        if(adj){
            T rc=R[0][0][0];
            t[3]=t[3]/j;
            for(int i:{0,1,2,4})t[i]=(t[i]+R[i][3][0]*t[3])/(j-rc);
        }else if(c.kind==1){
            for(int i:{0,2,3,4})t[i]=t[i]/j;
            for(int i:{0,2,3,4})t[1]=t[1]+R[1][i][0]*t[i];
            t[1]=t[1]/(j-R[1][1][0]);
        }else if(c.kind==0){
            for(int i:{0,2}){
                T h=j-R[i][i][0],l=j-R[i+1][i+1][0],u=R[i][i+1][0],v=R[i+1][i][0];
                T det=h*l-u*v;
                T z=(l*t[i]+u*t[i+1])/det;
                t[i+1]=(h*t[i+1]+v*t[i])/det;t[i]=z;
            }
            for(int i=0;i<4;i++)t[4]=t[4]+R[4][i][0]*t[i];
            t[4]=t[4]/(j-R[4][4][0]);
        }else for(T&x:t)x=x/j;
        y[j]=std::move(t);
    }
    vector<F> loss(5),err(5);
    for(int i=0;i<5;i++)for(int k=0;k<5;k++){
        F sum=0;
        for(int j=0;j<N;j++){
            if(j)sum=sum+R[i][k][N-j].norm();
            loss[i]=loss[i]+(sum+R[i][k].node().tail)*y[j][k].norm();
        }
    }
    bool ok=false;
    for(int it=0;it<100;it++){
        ok=true;
        for(int i=0;i<5;i++){
            F r=loss[i];
            for(int j=0;j<5;j++){auto&b=R[i][j].node();r=r+(b.size+b.tail)*err[j];}
            if(!(up(r/N)<err[i])){ok=false;err[i]=up(r*1.1L/N+1e-64L);}
        }
        if(ok)break;
    }
    require(ok,"linear tail");
    V val(5);
    for(int i=0;i<5;i++){
        for(int j=N-1;j>=0;j--)val[i]=y[j][i]+(sign>0?val[i]:-val[i]);
        val[i].widen(err[i]);
    }
    return val;
}
V linear(Mat M,V r,T& det){
    det=1;
    int d=r.size();
    for(int i=0;i<d;i++){
        int p=i;for(int j=i+1;j<d;j++)if(abs(M[p][i].mid())<abs(M[j][i].mid()))p=j;
        swap(M[p],M[i]);swap(r[p],r[i]);
        T pivot=M[i][i];det=det*(p==i?pivot:-pivot);r[i]=r[i]/pivot;
        for(int k=i+1;k<d;k++)M[i][k]=M[i][k]/pivot;
        for(int j=0;j<d;j++)if(j!=i){
            T x=M[j][i];r[j]=r[j]-x*r[i];
            for(int k=i+1;k<d;k++)M[j][k]=M[j][k]-x*M[i][k];
        }
    }
    return r;
}
void show(V y);
V ordinary(T q,T s,V y,T z,T next,int order){
    N=order;
    T scale=(next-z)/(next+z);
    tape.clear();Chart b(2,q,y[5],y[6],scale,z);
    solve_bg(b);
    auto R=matrix(b,s);y.resize(5);
    y=flow(b,R,y,1);
    y.push_back(b.a.val());y.push_back(b.Y[1].val());return y;
}
V carry(T q,T s,V y,T z,T end){
    return ordinary(q,s,y,z,end,58);
}
V mode(T q,V p,T s,T& orientation){
    auto b=inner(0,q,p[0]);solve_bg(b);
    auto R=matrix(b,s);Mat col;
    for(int j:{0,2}){
        V y(5);y[j]=1;y[j+1]=j+2;
        y[4]=-(R[4][0][0]*y[0]+R[4][3][0]*y[3])/R[4][4][0];
        col.push_back(flow(b,R,y,1));
    }
    for(auto&v:col){v.push_back(b.a.val());v.push_back(b.h.val()/6);}
    for(auto&v:col){
        v=carry(q,s,v,T(1)/6,T(1)/4);
        v=carry(q,s,v,T(1)/4,T(1)/3);v.resize(5);
    }
    N=72;b=inner(1,q,p[1]);solve_bg(b);
    R=matrix(b,s);Mat basis;
    auto ind=R[1][1][0];require(ind.mid()-ind.norm(1)>1.00001L&&ind.mid()+ind.norm(1)<1.99999L,"index");
    for(int i:{0,2,3,4}){
        V y(5);y[i]=1;y[1]=-R[1][i][0]/R[1][1][0];
        basis.push_back(y);col.push_back(flow(b,R,y,-1));
    }
    for(int i=2;i<6;i++){
        col[i].push_back(b.a.val(-1));col[i].push_back(b.h.val(-1)*3/5);
    }
    for(int i=2;i<6;i++){
        col[i]=carry(q,s,col[i],T(3)/5,T(9)/20);
        col[i]=carry(q,s,col[i],T(9)/20,T(1)/3);col[i].resize(5);
    }
    for(auto&v:col)show(v);
    Mat M(5,V(5));
    for(int i=0;i<5;i++)for(int j=0;j<5;j++)M[i][j]=j?col[j+1][i]:-col[1][i];
    // Constant numerical left preconditioner. The validated pivots below
    // also imply that the preconditioner has full rank.
    Mat P(5,V(5)),A0=M;
    for(auto&v:A0)for(auto&c:v)c=T(c.mid());
    for(int k=0;k<5;k++){
        V v(5);v[k]=1;
        V a0=linear(A0,v,orientation);
        for(int i=0;i<5;i++)P[i][k]=T(a0[i].mid());
    }
    Mat L(5,V(5));V rhs(5);
    for(int i=0;i<5;i++)for(int j=0;j<5;j++){
        rhs[i]=rhs[i]+P[i][j]*col[0][j];
        for(int k=0;k<5;k++)L[i][k]=L[i][k]+P[i][j]*M[j][k];
    }
    V w=linear(L,rhs,orientation);
    // A posteriori residual with cancellation before norm bounds
    V r(5);
    for(auto&v:w)v.e=0;
    for(int i=0;i<5;i++){
        r[i]=col[0][i];
        for(int j=0;j<5;j++)r[i]=r[i]-M[i][j]*w[j];
    }
    for(int i=0;i<5;i++){
        rhs[i]=0;for(int j=0;j<5;j++)rhs[i]=rhs[i]+P[i][j]*r[j];
    }
    V fix=linear(L,rhs,orientation);
    for(int i=0;i<5;i++)w[i]=w[i]+fix[i];
    V y(5);for(int i=0;i<5;i++)for(int j=0;j<4;j++)y[i]=y[i]+basis[j][i]*w[j+1];
    N=72;b=inner(1,q,p[1]);solve_bg(b);
    R=matrix(b,s);
    V val=flow(b,R,y,1);
    val.push_back(b.a.val());val.push_back(5*b.h.val()/3);
    show(val);
    val=carry(q,s,val,T(5)/3,T(9)/4);
    return carry(q,s,val,T(9)/4,3);
}

bool debug=false;
void show(V y){
    if(debug){for(auto&a:y)cerr<<a.mid()<<"("<<a.e<<") ";cerr<<endl;}
}
V cone(T q,T s,T a,T d,T end){
    T scale=(1-q*end)/(1+q*end);
    tape.clear();N=76;
    Chart f(2,q,a,d,scale,end);
    solve_bg(f);
    a=f.a.val();d=f.Y[1].val();
    tape.clear();Chart b(3,q,a,d,-scale,1/q);
    solve_bg(b);
    auto R=matrix(b,s);
    V row;
    for(int i=0;i<5;i++)row.push_back(R[3][i][0]);
    T rc=row[3];require(rc.mid()+rc.norm(1)<-1e-8L,"cone indicial sign");
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)swap(R[i][j],R[j][i]);
    for(int i=0;i<5;i++)for(int j=0;j<5;j++){
        E h=R[i][j];
        for(auto&v:h.node().c)v=-v;
        if(i==j){h[0]=h[0]+rc;h.node().size=up(h.node().size+rc.norm());}
    }
    return flow(b,R,row,1,true);
}
A parse(string s){
    auto i=s.find(','),j=s.find(']');
    require(i!=string::npos&&s.substr(j+1)=="e-34","ball");
    return hull(A(s.substr(1,i-1)+"e-34"),A(s.substr(i+1,j-i-1)+"e-34"));
}
V data(T q,int id){
    ifstream input("visibility.release");
    string line;
    while(getline(input,line)){
        string tag;int j;
        istringstream row(line);row>>tag>>j;
        if(tag!="pressure"||j!=id)continue;
        for(int i=0;i<5;i++)row>>tag;
        T t=(q*1000000-(265+530*id))/530;
        require(t.norm()<1,"disk containment");
        V y;
        for(int i=0;i<2;i++){
            V co;
            for(int k=0;k<12;k++){row>>tag;co.push_back(parse(tag));}
            T z;for(int k=11;k>=0;k--)z=z*t+co[k];
            row>>tag;z.widen(high(parse(tag)));
            y.push_back(z);
        }
        return y;
    }
    throw runtime_error("background missing");
}
Mat bundle(const vector<Mat>&m,int a,int b){
    if(a+1==b)return m[a];
    int c=(a+b)/2;
    auto x=bundle(m,a,c),y=bundle(m,c,b);
    Mat z(x.size(),V(5));
    for(int j=0;j<int(x.size());j++)for(int i=0;i<5;i++)for(int k=0;k<5;k++)z[j][i]=z[j][i]+y[k][i]*x[j][k];
    return z;
}
V propagate(T q,T s,int id,int end){
    T det;
    N=72;
    auto p=data(q,id);show(p);
    auto y=mode(q,p,s,det);show(y);
    vector<Mat> mats;
    T z=3;
    while(z.mid()<end){
        T next=z.mid()*1.5L<end?z*3/2:T(end);
        N=z.mid()<4?58:42;
        T scale=(next-z)/(next+z);
        tape.clear();Chart b(2,q,y[5],y[6],scale,z);
        solve_bg(b);
        auto R=matrix(b,s);y.resize(5);
        Mat m(5,V(5));
        for(int i=0;i<5;i++){m[i][i]=1;m[i]=flow(b,R,m[i],1);}
        mats.push_back(m);
        z=next;
        y.push_back(b.a.val());y.push_back(b.Y[1].val());
    }
    auto map=bundle(mats,0,mats.size());
    V result(5);
    for(int i=0;i<5;i++)for(int j=0;j<5;j++)result[i]=result[i]+map[j][i]*y[j];
    result.push_back(y[5]);result.push_back(y[6]);show(result);
    return result;
}
}
