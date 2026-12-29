#include <grproof/arb_core.hpp>
#include <iostream>
using namespace grproof;
using namespace std;
namespace {
using A=Arb;
thread_local int D=0;thread_local bool formal=false,disk=false;
A mag(const A&x){return upper(abs(x));}
struct T {
    ArbPoly p;
    T()=default;
    T(const A&x){arb_poly_set_arb(p.v,x.v);}
    T(long x):T(A(x)){}
    A get(int i=0)const{A a;arb_poly_get_coeff_arb(a.v,p.v,i);return a;}
    void set(int i,const A&x){arb_poly_set_coeff_arb(p.v,i,x.v);}
    A norm(int start=0)const{
        A a;for(int i=start;i<p.v->length;i++)a=a+mag(get(i));return upper(a);
    }
    void widen(const A&x){int j=disk?D:0;set(j,inflate(get(j),mag(x)));}
    A range()const{return inflate(get(),norm(1));}
    friend T operator+(const T&a,const T&b){T y;arb_poly_add(y.p.v,a.p.v,b.p.v,precision);return y;}
    friend T operator-(const T&a,const T&b){T y;arb_poly_sub(y.p.v,a.p.v,b.p.v,precision);return y;}
    friend T operator-(const T&a){T y;arb_poly_neg(y.p.v,a.p.v);return y;}
    friend T operator*(const T&a,const T&b){
        T y;arb_poly_mul(y.p.v,a.p.v,b.p.v,precision);
        if(y.p.v->length>D+1){
            auto e=formal?A(0):y.norm(D+1);arb_poly_truncate(y.p.v,D+1);y.set(D,inflate(y.get(D),e));
        }
        return y;
    }
    friend T operator/(const T&a,const T&b){
        if(b.p.v->length<=1){
            T y; A d=b.get(); require(d.disjoint_from_zero(),"divisor");arb_poly_scalar_div(y.p.v,a.p.v,d.v,precision);return y;
        }
        T y;require(b.range().disjoint_from_zero(),"parameter divisor");
        arb_poly_div_series(y.p.v,a.p.v,b.p.v,D+1,precision);if(formal)return y; y.set(D,0);
        A tail=(a-y*b).get(D)/b.range();y.set(D,disk?inflate(A(0),mag(tail)):tail);return y;
    }
    T point()const{T y;for(int i=0;i<=D;i++)y.set(i,mid(get(i)));return y;}
};
[[maybe_unused]] T root(const T&x){
    T a(sqrt(x.get()));
    for(int i=1;i<=D;i*=2)a=((a+x/a)/2).point();
    return a+(x-a*a)/(sqrt(x.range())+a.range());
}
using V=vector<T>;
struct Node{
    int a,b; char op;
    V c;
    A size,tail,loss;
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
            for(int i=0;i<=j;i++)if(a[i].p.v->length&&b[j-i].p.v->length)r=r+a[i]*b[j-i];
        }
        if(o.op=='/'){
            r=a[j];for(int i=1;i<=j;i++)if(b[i].p.v->length&&o.c[j-i].p.v->length)r=r-b[i]*o.c[j-i];r=r/b[0];
        }
        o.c[j]=std::move(r);
    }
}
A discarded(const Node&a,const Node&b){
    A e,s;
    for(int i=1;i<N;i++){s=s+b.c[N-i].norm();e=e+s*a.c[i].norm();}
    return upper(e);
}
void tails(int first,bool init){
    for(int k=first;k<int(tape.size());k++){
        auto &o=tape[k],&a=tape[o.a],&b=tape[o.b];
        if(init){A s;for(auto&c:o.c)s=s+c.norm();o.size=upper(s);}
        if(o.op=='c')continue;
        A r;
        if(o.op=='+'||o.op=='-')r=a.tail+b.tail;
        if(o.op=='*'){if(init)o.loss=discarded(a,b);r=(a.size+a.tail)*b.tail+a.tail*b.size+o.loss;}
        if(o.op=='/'){
            A d=lower(abs(b.c[0].range()))-(b.size-b.c[0].norm())-b.tail;
            if(!(d>0)){cerr<<"first "<<first<<" b "<<o.b<<" k "<<k<<" "<<b.size.str()<<" "<<b.c[0].range().str()<<" "<<b.tail.str()<<endl;throw runtime_error("den");}
            if(init){o.loss=discarded(b,o);}
            r=(a.tail+b.tail*o.size+o.loss)/d;
        }
        o.tail=upper(r);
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
        if(k==2)n=(2*F-g*density/(z*(1-a)))/(z-1);
        E Z=z*n;
        m=Z-2*F;l=1-a+m-q*Z;
        B=2*F-(z-1)*n;
        h=(1-a)*B/g; H=(1+q*a)/(1-a);
        E U=(1+3*q)*a+2;
        da=(1-a)*((1+a*q)*Z-U/g);
        G=(n+2)*U+Z*(2*q-8-(13*q+3)*a+n*(q*q-q-2-a*q*g)+Z*(a*q*g-3*q*q+q+4));
        // x d/dx = f D
        f=k==0?1/(2*(1-x)*l):x/((1-x*x)*l);
        J=k==1?-1/(2*(1+x)*l):f/(1-z);
        Y={a,n};R={f*da,J*G/g};
        if(k==2){
            Y={a,density};
            R={f*da,f*density*(2-(g+2*q*a)*Z)};
        }
    }
};
void enclose(int first,W Y,W R){
    for(int it=0;it<50;it++){
        tails(first,it==0);
        bool ok=true;
        for(size_t j=0;j<Y.size();j++){
            A need=R[j].node().tail/N;
            auto &t=Y[j].node().tail;
            if(!(need<t)){ok=false;t=upper(need*A("1.2")+A("1e-58"));}
        }
        if(ok)return;
    }
    for(E y:Y)cerr<<"tail "<<y.node().tail.str()<<endl;
    throw runtime_error("tail");
}
W variations(Chart&b,E u,E v){
    int end=tape.size();E zero(0);
    W d(end,zero);d[b.a.i]=u;d[b.n.i]=v;
    for(int i=0;i<end;i++){
        auto op=tape[i].op;
        if(op=='c')continue;
        int j=tape[i].a,k=tape[i].b;
        E a=zero,c=zero,y=zero;a.i=j;c.i=k;y.i=i;
        if(op=='+')d[i]=d[j]+d[k];
        if(op=='-')d[i]=d[j]-d[k];
        if(op=='*')d[i]=d[j]*c+a*d[k];
        if(op=='/')d[i]=(d[j]-y*d[k])/c;
    }
    return {d[b.R[0].i],d[b.R[1].i]};
}
void solve_bg(Chart&b,bool deriv=false){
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
    if(!formal)enclose(0,b.Y,b.R);
    if(!deriv)return;
    int first=tape.size();
    E u(b.kind==1?1:0),v(b.kind==1?-j10/j11:T(1));
    W rhs=variations(b,u,v);
    step(first,0);
    for(int i=1;i<N;i++){
        step(first,i);
        u[i]=rhs[0][i]/(i-j00);
        v[i]=(rhs[1][i]+j10*u[i])/(i-j11);
        step(first,i);
    }
    if(!formal)enclose(first,{u,v},rhs);
    b.Y.push_back(u);b.Y.push_back(v);
}
Chart inner(int k,T q,T p){
    tape.clear();
    T a=k?p:-2/(1+3*q);
    T B=q-3-(5*q+1)*a,C=(3*q+1)*a+2;
    T n=k?(root(B*B-4*(1-q*q)*C)-B)/(2*(1-q*q)):p;
    return Chart(k,q,a,n,k?T(1)/2:T(2)/5,k?T(1):T(1)/2);
}
V shoot(T q,T p,int k,bool deriv=true){
    Chart b=inner(k,q,p);
    solve_bg(b,deriv);V r;
    for(E x:b.Y)r.push_back(x.val(k?-1:1));
    return r;
}
V match(T q,T u,T v){
    V a=shoot(q,u,0),b=shoot(q,v,1);
    T t=a[0]-b[0],w=a[1]-b[1],d=a[2]*b[3]-a[3]*b[2];
    return {(b[3]*t-b[2]*w)/d,(a[3]*t-a[2]*w)/d,b[3]/d,-b[2]/d,a[3]/d,-a[2]/d};
}
V background(T q,int degree,int order){
    T Q(q.get()),u=T(A("2.997448"))-76*Q+900*Q*Q,v=T(A("-1.341117"))-4*Q+20*Q*Q;
    formal=true;for(int j:{-3,-2,-1,0,1,2,4,8,16,32}){
        D=max(0,min(j,degree)); N=j==0?order:min(order,78+4*j);
        auto r=match(D?q:T(q.get()),u,v);
        u=(u-r[0]).point();v=(v-r[1]).point();
        if(j>=degree)break;
    }
    formal=false;D=degree;N=order;
    auto r=match(D?q:T(q.get()),u,v);

    A eps=upper(4*(r[0].norm()+r[1].norm())+A("1e-35"));
    require(eps<A("1e-16"),"background precision");
    T U=u,V0=v;
    u.widen(A("1e-14"));v.widen(A("1e-14"));
    auto a=shoot(q,u,0),b=shoot(q,v,1);
    for(int i:{0,1}){
        auto x=r[2+2*i],y=r[3+2*i];
        A defect=(1-i-x*a[2]-y*a[3]).norm()+(i+x*b[2]+y*b[3]).norm();

        require(defect<A(1)/2,"Jacobian");
    }
    U.widen(eps);V0.widen(eps);return {U,V0};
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
        dN.node().tail=upper(c.G.node().tail/lower(abs(c.x[1].range())));
        dN[N-1].widen(dN.node().tail);
        dN=2*l*t*n-(1+c.x)*dN/(2*g);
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
    E wave=f/(1-xi);
    for(int j=0;j<5;j++){
        sk[j]=J*(sk[j]+2*xi*a*sp[j]);
        sc[j]=wave*(sc[j]-2*(m-a)*sp[j]);
    }
    sk[0]=sk[0]+J*t*d;sk[1]=sk[1]+J*(t*e-w)-f*u2;
    sc[2]=sc[2]+wave*xi*d;sc[3]=sc[3]+wave*(xi*e-w)-f*u4;
    sp[4]=sp[4]-u3;for(auto& i:sp)i=f*i;
    Grid R={{-f*u2,f,0,0,0},sk,{0,0,-f*u4,f,0},sc,sp};
    for(int i=0;i<N;i++)step(first,i);
    tails(first,true);
    return R;
}
V mv(const Grid&R,const Mat&y,int j){
    V t(5);
    for(int i=0;i<5;i++)for(int k=0;k<5;k++)for(int h=1;h<=j;h++){
        const auto &a=R[i][k][h],&b=y[j-h][k];if(a.p.v->length&&b.p.v->length)t[i]=t[i]+a*b;
    }
    return t;
}
V flow(Chart&c,const Grid&R,V y0,int sign){
    Mat y(N,V(5));y[0]=y0;
    for(int j=1;j<N;j++){
        V t=mv(R,y,j);
        if(c.kind==1){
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
    vector<A> loss(5),err(5);
    for(int i=0;i<5;i++)for(int k=0;k<5;k++){
        A sum;
        for(int j=0;j<N;j++){
            if(j)sum=sum+R[i][k][N-j].norm();
            loss[i]=loss[i]+(sum+R[i][k].node().tail)*y[j][k].norm();
        }
    }
    bool ok=false;
    for(int it=0;it<100;it++){
        ok=true;
        for(int i=0;i<5;i++){
            A r=loss[i];
            for(int j=0;j<5;j++){auto&b=R[i][j].node();r=r+(b.size+b.tail)*err[j];}
            if(!(r<N*err[i])){ok=false;err[i]=upper(r*A("1.1")/N+A("1e-54"));}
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
        int p=i;for(int j=i+1;j<d;j++)if(abs(M[p][i].get())<abs(M[j][i].get()))p=j;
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
void geometry(Chart&b){
    for(int j=b.kind==1?-32:0;j<32;j++){
        A t=hull(A(j),A(j+1))/32;
        auto at=[&](E f){
            A r;
            for(int i=N-1;i>=0;i--)r=r*t+f[i].range();
            return inflate(r,f.node().tail);
        };
        A a=at(b.a),l=at(b.l),h=at(b.h),q=b.q[0].range(),z=at(b.z);
        require(a<0&&l>0&&h>0&&q*z<1&&1+q*z*(2*h*at(b.H)-a*a)>0,"background geometry");
    }
    if(b.kind==1){
        A a=b.a[0].range(),l=b.l[0].range(),n=b.n[0].range(),q=b.q[0].range();
        require(2*(1-q*q)*n+q-3-(5*q+1)*a>0,"sonic slope");
        require((1-a)*580>1000*l&&(1-a)*659<2000*l,"sonic index");
    }
}
V mode(T q,V p,T s,T& orientation){
    auto b=inner(0,q,p[0]);solve_bg(b);geometry(b);
    auto R=matrix(b,s);Mat col;
    for(int j:{0,2}){
        V y(5);y[j]=1;y[j+1]=j+2;
        y[4]=-(R[4][0][0]*y[0]+R[4][3][0]*y[3])/R[4][4][0];
        col.push_back(flow(b,R,y,1));
    }
    b=inner(1,q,p[1]);solve_bg(b);geometry(b);
    R=matrix(b,s);Mat basis;
    for(int i:{0,2,3,4}){
        V y(5);y[i]=1;y[1]=-R[1][i][0]/R[1][1][0];
        basis.push_back(y);col.push_back(flow(b,R,y,-1));
    }
    Mat M(5,V(5));
    for(int i=0;i<5;i++)for(int j=0;j<5;j++)M[i][j]=j?col[j+1][i]:-col[1][i];
    V w=linear(M,col[0],orientation);
    V y(5);for(int i=0;i<5;i++)for(int j=0;j<4;j++)y[i]=y[i]+basis[j][i]*w[j+1];
    V val=flow(b,R,y,1);
    val.push_back(b.a.val());val.push_back(3*b.h.val());return val;
}

V outside(T q,T s,V y,A end){
    A z=3;
    while(z<end){
        A next=z*A(3)/2;
        if(!(next<end))next=end;
        N=z<4?68:((q.range()*next>A(".55"))?72:48);
        A scale=(next-z)/(next+z);
        tape.clear();Chart b(2,q,y[5],y[6],T(scale),T(z));
        solve_bg(b);geometry(b);
        auto R=matrix(b,s);y.resize(5);
        y=flow(b,R,y,1);
        y.push_back(b.a.val());y.push_back(b.Y[1].val());
        z=next;
    }
    return y;
}
A rat(long a,long b=1000){return A(a)/b;}
A span(long a,long b,long d=1000){return hull(A(a),A(b))/d;}
A part(A a,A b,int i,int count){return a+(b-a)*hull(A(i),A(i+1))/count;}
using Row=array<A,5>;
// Apply (1-xi)(D+u4) on the quotient chart J=M+C.
template<class B>
auto generator(B a,B density,B u,B xi,B s){
    using Line=array<B,5>;
    B q=xi*u,g=1+q,F=(1+q*a)/g,H=(1+q*a)/(1-a),h=u*density;
    B m=u*(2*F-g*density/(1-a))/(1-u),N0=2*F+m,n=u*N0;
    B l=1-a+m-q*N0,da=m-a*l-q*a*a*N0;
    B dd=density*(-2*q*a*(1+2*(1+q*a)/g)-(g+2*q*a)*m);
    B dN=(2*q*da/g-g*u*((dd-2*l*density)/(1-a)+density*da/((1-a)*(1-a)))-2*l*n)/(1-u);
    B W=2*h*H-a*a,Z=1+xi*W,b=s*(1-a),w=q*a*N0-1,v=l+a*(q*N0-1);
    B mp=-2*q*da/g+(l+w)*m-q*a*(q*N0-1)*N0+(1-q)*dN;
    B ef=-2*(2*q*N0*n+2*h-6*h*H-2*a*(m-a));
    B ek=6*u*Z+2*q*a*(2*m+a)-4*q*h-2*W;
    B r=4*a+q*(m+2*a),d=b*(b+v)-s*da,e=2*b+v,t=1-xi;
    Line sp={-2*n,0,-2*n*xi,-1,-b-2*m};
    Line sk={r*b+ek+d,r-(N0+2)*u+e-w*u,g*xi*a*b+ek*xi-2*Z*g,g*xi*a-(1-q),2*(-m*(1-q)+(q*N0+1)*a*g)};
    Line sc={ef+4*(m-a)*b,4*(m-a),ef*xi+4*Z+3*xi*m*b+xi*d,3*xi*m-5*q*N0+2+xi*e-w,-2*(2*q*N0*m-2*(m-a)+mp)};
    for(int j=0;j<5;j++){
        sk[j]=-t*(sk[j]+2*q*a*sp[j])/(1-u);
        sc[j]=sc[j]-2*(m-a)*sp[j];
        sp[j]=t*sp[j];
    }
    sk[1]=sk[1]+2*l*t;
    sp[4]=sp[4]+l*t;
    sc[3]=sc[3]+t;
    array<Line,5> R={Line{2*l*t,t,0,0,0},sk,Line{0,0,0,t,0},sc,sp};
    for(auto &x:R)x[2]=x[2]-x[3];
    return R;
}
Row widths(bool far){
    if(far)return {rat(650),rat(790),rat(300),A(1),rat(500)};
    return {rat(280),rat(500),rat(250),A(1),rat(300)};
}
// Validate rates in d/d log y. The affine remainder encloses the
// difference from the constant-coefficient limit divided by delta/1e-8.
void transfer(){
    auto h=widths(true);
    int prev=D;D=1;
    T a,u,x;
    a.set(1,span(-4,0,100000000));u.set(1,span(0,1,100000000));x.set(1,span(0,49,100000000));
    T q=x*u,g=1+q,s=span(341,420),density=span(7,12,1),F=(1+q*a)/g;
    T m=u*(2*F-g*density/(1-a))/(1-u),l=1-a+m-q*(2*F+m);
    auto R=generator(a,density,u,x,s);
    for(int i=0;i<5;i++){
        A rate;
        for(int j=0;j<5;j++){
            T b=R[i][j]/((1-x)*l);
            if(i==j)b=b-((4+s)*l-s)/l;
            rate=rate+mag(b.get(1))*h[j]/h[i];
        }
        require(rate<rat(1,100000),"overlap perturbation");
    }
    D=prev;
    A S=span(341,420);
    require(-2+h[1]/h[0]<-rat(700)&&-2*S-3+(S*(S+1)*h[0]+h[2])/h[1]<-rat(700)
        &&-S-3+h[2]/h[4]<-rat(700)&&1/h[2]<4,"stable logarithmic norm");
    require(rat(1,100000)*2<rat(1,1000)&&rat(700)-rat(1)>rat(500),"overlap decay");
    require(rat(14,1000)*rat(14,1000)>rat(140,1000000)&&
        4096*4096*rat(140,1000000)<49*49,"matching scale");
}

void barrier(bool far){
    auto h=widths(far);
    for(int j=0;j<16;j++)for(int k=0;k<16;k++)for(int m=0;m<4;m++)for(int n=0;n<4;n++){
        A a=part(far?-rat(56):-rat(400),0,j,16),xi=part(far?A(0):rat(480),1,k,16);
        A u=part(0,far?rat(1,4096):rat(1,70),m,4);
        A s=part(rat(341),rat(420),n,4);
        auto R=generator(a,span(7,12,1),u,xi,s);
        for(int i:{0,1,2,4})for(int sign:{-1,1}){
            if(!far&&i==2&&sign<0)continue;
            A face=sign*h[i];
            A val;
            for(int t=0;t<5;t++){
                A x=t==i?face:t==3?A(1):!far&&t==2?hull(0,h[t]):hull(-h[t],h[t]);
                val=val+sign*(R[i][t]-face*R[3][t])*x;
            }
            if(!(val<0)){cerr<<"barrier "<<far<<" "<<j<<" "<<k<<" "<<m<<" "<<n<<" "<<i<<" "<<sign<<" "<<val.str()<<endl;throw runtime_error("cone");}
        }
        A v=R[3][3];
        for(int t:{0,1,2,4})v=v+R[3][t]*(!far&&t==2?hull(0,h[t]):hull(-h[t],h[t]));
        if(!(v>0)){cerr<<"growth "<<far<<" "<<j<<" "<<k<<" "<<v.str()<<endl;throw runtime_error("cone");}
    }

}

void newtonian(){
    Precision bits(288);
    T s=A(".352156"),det;s.set(1,A(".00032"));
    V p=background(0,0,158);
    D=16;N=158;disk=true;
    auto y=mode(0,p,s,det);
    y=outside(0,s,y,32768);
    T J=y[2]+y[3];
    A lead=lower(abs(J.get(1)))-mag(J.get())-J.norm(2);
    require(lead>A("0.00015"),"Newton contour margin");
    require(lead>0,"Newton winding");
    auto h=widths(true);
    for(int k:{0,1,2,4}){

        require(y[k].norm()<h[k]*lead,"Newton boundary");
    }
    require(y[5].range()>-rat(24)&&y[5].range()<0&&y[6].range()>7&&y[6].range()<10,"Newton exterior");
    // xi=q=0. Only b,e,d and r*b carry complex s. Add a uniform
    // entrywise perturbation to the real matrix at the disk centre.
    for(int j=0;j<16;j++){
        auto R=generator(part(-rat(24),0,j,16),span(7,12,1),span(0,1,32768),A(0),s.get());
        A delta=rat(2),growth=R[3][3]-delta;
        for(int k:{0,1,2,4})growth=growth-(abs(R[3][k])+delta)*h[k];
        for(int k:{0,1,2,4}){
            A rate=R[k][k]+delta;
            for(int t=0;t<5;t++)if(t!=k)rate=rate+(abs(R[k][t])+delta)*h[t]/h[k];
            require(rate<growth,"complex cone");
        }
    }
    disk=false;
}

constexpr int bounds[]={0,20,40,60,80,100,120,140,156,173,192,214,237,264,293,326,362,402,447,497,552,613,682,758,842,936,1040,1156,1284,1427,1586,1763,1959,2177,2419,2688,2987,3320,3690,4100,4557,5064,5627,6254,6950,7723,8583,9538,10600};
A evaluate(const T&f,A t){
    A r;for(int j=D;j>=0;j--)r=r*t+f.get(j);return r;
}
string test(int i){
    Precision bits(256);
    int lo=bounds[i],hi=bounds[i+1];
    bool far=i<7;
    A z=far?4096:max(70,(560000+lo-1)/lo);
    require(far||lo*z>A(480000),"terminal xi");
    T q=rat(lo+hi,2000000);q.set(1,rat(hi-lo,2000000));
    V p=background(q,12,126);
    int orientation=0;
    for(int sign:{-1,1}){
        T s=rat(sign<0?341:420),det;
        N=126;V y=mode(q,p,s,det);
        y=outside(q,s,y,z);
        auto h=widths(far);
        for(int j=0;j<32;j++){
            A x=part(-1,1,j,32),a=evaluate(y[5],x),d=evaluate(y[6],x);
            require(a<0&&a>(far?-rat(56):-rat(400))&&d>7&&d<rat(10400),"tail entry");
            A J=sign*evaluate(y[2]+y[3],x);
            require(J>0&&sign*evaluate(y[2],x)>0,"signed entry");
            for(int k:{0,1,2,4})require(abs(evaluate(y[k],x))<h[k]*J,"cone width");
            A det0=evaluate(det,x);require(det0.disjoint_from_zero(),"orientation");
            if(!orientation)orientation=det0>0?1:-1;
            require(orientation*det0>0,"orientation mismatch");
        }
    }
    string out=to_string(orientation);
    for(int x:{-1,1})for(auto &f:p)out+=" "+evaluate(f,x).canonical(16);
    return out;
}
}
int main(int argc,char**argv){
    try{
        require(argc==2,"shard index required");
        int j=stoi(argv[1]);
        if(j==-2){transfer();barrier(true);barrier(false);newtonian();return 0;}
        if(j==-1){barrier(true);barrier(false);return 0;}
        if(j>=100&&j<148){cout<<test(j-100)<<"\n";return 0;}
        require(j>=0&&j<16,"shard");
        transfer();barrier(true);barrier(false);
        if(j==0){newtonian();cout<<"Newton disk 352156 +/- 320 e-6 count 1 margin > 0.00015\n";}
        auto seq=parallel_for_deterministic(3,3,[j](size_t k){return test(j+16*int(k));});
        for(int k=0;k<3;k++){
            int i=j+16*k;
            cout<<"panel "<<i<<" ["<<bounds[i]<<","<<bounds[i+1]<<"]/1000000 orientation "<<seq[k]<<" rates 341 420 /1000 signs - +\n";
        }
        tape.clear();tape.shrink_to_fit();flint_cleanup_master();return 0;
    }catch(const exception&e){cerr<<e.what()<<endl;return 1;}
}
