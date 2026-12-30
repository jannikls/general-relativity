#include "solver.hpp"
// Error in the two terminal jets by differentiating the residual of the
// clearance. The integrated h,p components have zero differential defect.
void rectangle(){
    Basis basis(8);
    Path y(basis,0,{pi2()*299/10000,-pi2()*364/10000,0});
    y.coeff[basis.at(1,0)][0]=pi2()/20000;
    y.coeff[basis.at(0,1)][1]=pi2()/20000;
    int n=21;
    start(y,pow2(-11),n,1);
    march(y,dec(".66"),n,-1,.106,.0045);
    march(y,a0()-pow2(-14),n,-1,.106,.012);
    Series local(y,1,2,0);
    V z,w;
    for(auto& row:local.Q){z.push_back(row[1]);w.push_back(2*row[2]);}
    State u;
    for(int k=0;k<3;k++){
        u[k]=inflate(y.coeff[0][k],y.err[k]);
        for(int i=1;i<basis.count;i++)u[k]=inflate(u[k],y.coeff[i][k]);
    }
    auto f=field(y.r,u);
    State J=f.jac(y.r);
    A den=f.k*f.t;
    A z0=norm(local.residual(0)/den),ez=z0;
    for(int k=0;k<3;k++)ez=ez+norm(J[k])*y.err[k];
    auto g=along(y.r,u,inflate(z[0],size1(z,1)+ez),0);
    Jet r(y.r,1),b=g.u/g.t-g.L;
    Jet H=((0-4-3*g.u/(g.t*g.t))*g.s+2*b)/g.k;
    Jet P=(g.l+(2*r+(g.f-g.b*g.u/g.t)/g.t)*g.s+g.c*b)/g.k;
    Jet Q=g.lam(),kt=g.k*g.t;
    A ew=norm((local.residual(1)+norm(kt.d)*z0)/den)+norm(H.d)*y.err[0]+norm(P.d)*y.err[1]
        +norm(Q.d)*y.err[2]+norm(P.f)*y.err[2]+norm(H.f)*y.err[1]+norm(Q.f)*ez;
    cout<<"box steps "<<y.steps<<" errors "<<str(ez,8)<<" "<<str(ew,8)<<endl;
    int K=72;
    A lo=99,hi=0,ll=2,lh=1;
    auto cell=[&](int i){return band(A(2*i-K)/K,A(2*i+2-K)/K);};
    for(int i=0;i<K;i++)for(int j=0;j<K;j++){
        A a=cell(i),b=cell(j);
        State Y;
        for(int k=0;k<3;k++){
            V v;for(auto& u:y.coeff)v.push_back(u[k]);
            Y[k]=inflate(basis.value(v,a,b),y.err[k]);
        }
        Result t=finish(y.r,Y,inflate(basis.value(z,a,b),ez),inflate(basis.value(w,a,b),ew));
        lo=min(lo,-up(-t.amp));hi=max(hi,up(t.amp));ll=min(ll,-up(-t.lambda));lh=max(lh,up(t.lambda));
    }
    cout<<"cells "<<K*K<<" A "<<str(lo,12)<<" "<<str(hi,12)<<" lambda "<<str(ll,12)<<" "<<str(lh,12)<<endl;
    check(dec("8.7680")<lo&&hi<dec("10.1774")&&dec("1.56")<ll&&lh<dec("1.575"),"box");
}
