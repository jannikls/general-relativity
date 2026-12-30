#include "arb.hpp"
// Independent residual solver. Index a polynomial by parameter monomial, then by time.
// Ordinary and all singular charts use the same coefficient elimination on the
// twice-cleared equation. No power-series quotient is formed.
using V=vector<A>;
using M=vector<V>;
A conv(const V& a,const V& b,int n){
    A x;
    for(int i=max(0,n+1-int(b.size()));i<=min(n,int(a.size())-1);++i)mac(x,a[i],b[n-i]);
    return x;
}
V operator*(const V& a,const V& b){
    V c(a.size()+b.size()-1);
    for(int j=0;j<int(c.size());++j)c[j]=conv(a,b,j);
    return c;
}
V operator+(V a,const V& b){
    a.resize(max(a.size(),b.size()));
    for(size_t i=0;i<b.size();++i)a[i]=a[i]+b[i];
    return a;
}
V operator*(A a,V b){for(auto& x:b)x=a*x;return b;}
A sum(const V& a){A x;for(auto& u:a)x=x+u;return x;}
A size1(const V& a,int from=0){A x;for(int j=from;j<int(a.size());++j)x=x+norm(a[j]);return up(x);}
A polyRange(const V& a){return inflate(a[0]+a[1]/2,norm(a[1])/2+size1(a,2));}
struct Basis{
    int degree,count;
    vector<vector<pair<int,int>>> split;
    vector<pair<int,int>> spill;
    int at(int i,int j)const{return (i+j)*(i+j+1)/2+i;}
    Basis(int n):degree(n),count((n+1)*(n+2)/2),split(count){
        for(int i=0;i<=n;++i)for(int j=0;j<=n-i;++j)
        for(int k=0;k<=n;++k)for(int l=0;l<=n-k;++l){
            pair<int,int> t{at(i,j),at(k,l)};
            if(i+j+k+l<=n)split[at(i+k,j+l)].push_back(t);else spill.push_back(t);
        }
    }
    A value(const V& u,A x,A y)const{
        A b;
        for(int j=degree;j>=0;--j){
            A c;for(int i=degree-j;i>=0;--i)c=c*x+u[at(i,j)];
            b=b*y+c;
        }
        return b;
    }
};
struct Path{
    const Basis& b;
    A r;
    vector<State> coeff;
    State err;
    int steps=0;
    Path(const Basis& base,A x,State y):b(base),r(x),coeff(base.count){coeff[0]=y;}
    State point()const{
        State v=coeff[0];
        for(int i=0;i<3;i++)v[i]=inflate(v[i],err[i]);
        return v;
    }
};
struct Series{
    const Basis& b;
    int N,c;
    A r,d;
    M H,P,Q,T,S,L,E,W; // E=L*T-U, W=k*derivative-V with chart scalings
    V K,fp,gq,lp,mq,B,C,D;
    Series(const Path& y,A step,int degree,int chart):
     b(y.b),N(degree),c(chart),r(y.r),d(step),H(b.count,V(N+3)),P(b.count,V(N+2)),
     Q(b.count,V(N+1)),T(H),S(H),L(b.count,V(N+4)),E(b.count,V(2*N+6)),W(b.count,V(N+5)){
        V x{r,d},xa=x+V{3},xb=x+V{-2};
        K=A(1)/768*((c==1?V{1}:x)*(x+V{-6})*(c==2?V{13}:13*x+V{-18}));
        fp=A(5)/1728*(xa*(V{63}+x*(V{27}+(-1)*x)));
        gq=A(5)/1728*(xa*x*(V{6}+(-1)*x)*(V{3}+2*x));
        lp=A(1)/192*(V{21}+x);
        mq=A(1)/1536*(V{756}+x*(V{-312}+(-41)*x));
        B=V{3}+A(1)/2*x;C=V{3}+A(-5)/2*x;D=A(9)/4*(xb*xb);
        for(int i=0;i<b.count;i++){
            H[i][0]=y.coeff[i][0];P[i][0]=y.coeff[i][1];Q[i][0]=y.coeff[i][2];
            V der(N+1);
            // Pass once for prediction. Rebuild E and W below using all coefficients.
            for(int j=0;j<=(c?N:N-1);j++){
                auto update=[&](){
                    T[i][j]=(c==3)?(B[0]*Q[i][j]+3*P[i][j])/(j+1)+P[i][j]/2:
                                         3*H[i][j]+conv(B,P[i],j);
                    S[i][j]=2*H[i][j]+conv(C,P[i],j)+conv(D,Q[i],j);
                    if(c==3&&j==0)S[i][j]=0;
                    if(c!=3)L[i][j]=4*H[i][j]-2*conv(x,P[i],j);
                    else if(j)L[i][j]=d*(4*H[i][j-1]-2*conv(x,P[i],j-1));
                    A e=conv(gq,Q[i],j)-conv(fp,P[i],j);
                    for(auto [l,k]:b.split[i])e=e+conv(L[l],T[k],j);
                    E[i][j]=e;
                    int u=j-(c==3);
                    W[i][j]=conv(K,der,j)-(c==3?d:A(1))*(conv(lp,P[i],u)+conv(mq,Q[i],u));
                };
                update();
                if(!c||i||j){
                    A e;
                    for(auto [l,k]:b.split[i])e=e+conv(T[l],W[k],j)+conv(S[l],E[k],j);
                    A den=K[0]*T[0][0];
                    if(c){
                        den=den*j+D[0]*E[0][0]+(c==3?A(0):gq[0]*S[0][0]-mq[0]*T[0][0]);
                        Q[i][j]=-e/den;
                        if(!(c==2&&j==1))Q[i][j]=mid(Q[i][j]);
                        der[j]=j*Q[i][j];update();
                    }else{
                        Q[i][j+1]=mid(-d*e/((j+1)*den));der[j]=(j+1)*Q[i][j+1]/d;
                        W[i][j]=W[i][j]+K[0]*der[j];
                    }
                }
                H[i][j+1]=d*P[i][j]/(j+1);P[i][j+1]=d*Q[i][j]/(j+1);
            }
            // Exact integrated polynomials. Covers all h and p coefficients omitted in prediction.
            for(int j=0;j<=N;++j)P[i][j+1]=d*Q[i][j]/(j+1);
            for(int j=0;j<=N+1;++j)H[i][j+1]=d*P[i][j]/(j+1);
            T[i]=3*H[i]+B*P[i];S[i]=2*H[i]+C*P[i]+D*Q[i];
            L[i]=4*H[i]+(-2)*(x*P[i]);
            V V0=lp*P[i]+mq*Q[i];
            if(c==3){
                T[i].erase(T[i].begin());T[i]=(1/d)*T[i];S[i][0]=0;
                V delta{0,d}; L[i]=delta*L[i];V0=delta*V0;
            }
            W[i]=K*der+(-1)*V0;
            E[i]=gq*Q[i]+(-1)*(fp*P[i]);
            for(auto [l,k]:b.split[i])E[i]=E[i]+L[l]*T[k];
        }
    }
    // Absolute sum in time and on full normalized parameter square.
    // For z,w requested separately we retain just the first two time coefficients.
    A residual(int only=-1)const{
        A e;
        for(int i=0;i<b.count;i++){
            V R{0};
            for(auto [l,k]:b.split[i]){
                if(only<0)R=R+W[l]*T[k]+S[l]*E[k];
                else R[0]=R[0]+conv(W[l],T[k],only)+conv(S[l],E[k],only);
            }
            e=e+size1(R,only<0?(c==2?2:c==3?1:0):0);
        }
        if(b.degree){
            auto bounds=[&](const M& m){
                V a;for(auto& v:m)a.push_back(only<0?size1(v):size1(V(v.begin(),v.begin()+only+1)));return a;
            };
            V t=bounds(T),s=bounds(S),w=bounds(W),a=bounds(E),l=bounds(L);
            A missed;
            for(auto [i,j]:b.spill){mac(e,w[i],t[j]);mac(e,s[i],a[j]);mac(missed,l[i],t[j]);}
            e=e+missed*sum(s);
        }
        return up(e);
    }
    A range(const M& m)const{
        A u=polyRange(m[0]);
        for(int j=1;j<b.count;++j)u=inflate(u,size1(m[j]));
        return u;
    }
    State tube()const{return {range(H),range(P),range(Q)};}
    void commit(Path& y,State err)const{
        for(int i=0;i<b.count;i++){
            State z{sum(H[i]),sum(P[i]),sum(Q[i])};
            for(int j=0;j<3;j++){
                y.coeff[i][j]=mid(z[j]);
                err[j]=up(err[j]+radius(z[j]));
            }
        }
        y.err=err;y.r=y.r+d;++y.steps;
    }
};
