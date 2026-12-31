// Second-pass tests on unconstrained pointwise variables and on an
// independent non-self-adjoint, arbitrary finite Jordan model.
#include <gmpxx.h>
#include <vector>

void curvatureJet(){
    // Algebraic curvature in the orthonormal frame. Complete by pair
    // symmetry, skewness and R0123 - R0213 + R0312 = 0.
    int n=0;
    Rat t[6][6];
    for(int i=0;i<6;i++)for(int j=i;j<6;j++)
        if(i||j!=5)t[i][j]=t[j][i]=var(n++);
    t[0][5]=t[5][0]=t[1][4]-t[2][3];
    auto ix=[](int i,int j){return (i==0)?j-1:(i==1?j+1:5);};
    auto R=[&](int i,int j,int k,int l)->Rat{
        if(i==j||k==l)return 0;
        int a=1;
        if(i>j){std::swap(i,j);a=-a;}
        if(k>l){std::swap(k,l);a=-a;}
        return a*t[ix(i,j)][ix(k,l)];
    };
    Mat Ric,B,F;
    Vec A;
    FOR(i){
        A[i]=var(n++);
        FOR(j){
            FOR(k)Ric[i][j]=Ric[i][j]+s(k)*R(k,i,k,j);
            if(i<j){
                B[i][j]=var(n++); B[j][i]=-B[i][j];
                F[i][j]=var(n++); F[j][i]=-F[i][j];
            }
        }
    }
    auto dw=[&](int i,int j){
        Rat z;
        FOR(k)FOR(l)FOR(m){
            int c=sign({j,k,l,m})*s(l)*s(m);
            if(c==0)continue;
            z=z+c*s(k)*B[i][k]*B[l][m];
            FOR(p)z=z+c*A[k]*R(m,l,i,p)*A[p];
        }
        return z;
    };
    FOR(i)FOR(j){
        Rat source,anti;
        FOR(k)FOR(l){
            FOR(m)source=source-2*sign({i,j,k,l})*A[k]*s(l)*Ric[l][m]*A[m];
            anti=anti+s(l)*s(k)*(R(l,i,k,j)+R(l,j,k,i))*F[k][l];
        }
        eq(dw(i,j)-dw(j,i),source,"twist identity");
        eq(anti,0,"Killing symmetrization");
        if(i<j)control(!source.zero(),"missing twist source");
    }
    total("twist_and_commutation");
    Mat dual=star(F),T;
    Rat re,im;
    FOR(i)FOR(j){
        re=re+s(i)*s(j)*F[i][j]*F[i][j];
        im=im+s(i)*s(j)*F[i][j]*dual[i][j];
    }
    FOR(i)FOR(j){
        FOR(k)T[i][j]=T[i][j]+2*s(i)*s(k)*F[i][k]*F[j][k];
        if(i==j)T[i][i]=T[i][i]-re/2;
    }
    FOR(i)FOR(j){
        Rat u,v;
        FOR(k){
            u=u+T[i][k]*T[k][j];
            v=v+T[i][k]*s(k)*F[k][j]-s(i)*F[i][k]*T[k][j];
        }
        eq(u,(i==j)*(re*re+im*im)/4,"stress projectors");
        eq(v,0,"commutation with stress");
    }
    total("stress_square_and_alignment");
}
namespace jordan {
using Q=mpq_class;
using Poly=std::vector<Q>;
using Col=std::vector<Poly>;
Poly add(Poly a,const Poly& b,int c=1){
    a.resize(std::max(a.size(),b.size()));
    for(size_t k=0;k<b.size();++k)a[k]+=c*b[k];
    return a;
}
Poly mul(const Poly& a,const Poly& b){
    Poly p(a.size()+b.size());
    for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j)p[i+j]+=a[i]*b[j];
    return p;
}
Poly derivative(const Poly& a){
    Poly d(a.size());
    for(size_t k=1;k<a.size();++k)d[k-1]=k*a[k];
    return d;
}
Q integral(const Poly& p){
    Q v=0;
    for(size_t k=0;k<p.size();++k)v+=p[k]/(k+1);
    return v;
}
// N has 1 on the superdiagonal. adj=true uses the transposed direction.
Col chain(int n,int j,bool adj){
    Col a(n,Poly(n+2));
    int start=j%n;
    Q term=adj&&j<n?-1:1;
    for(int k=0;k<n;++k){
        int i=start+(adj?k:-k);
        if(i>=0&&i<n)a[i][k+(adj?(j<n):(j>=n))]=term;
        term*=adj?-1:1;
        term/=(k+1);
    }
    return a;
}
Col op(const Col& a,bool adj){
    int n=a.size();
    Col b(n);
    for(int i=0;i<n;++i){
        b[i]=derivative(a[i]);
        int k=i+(adj?-1:1);
        if(k>=0&&k<n)b[i]=add(b[i],a[k],adj?1:-1);
    }
    return b;
}
void run(){
    int rows=0,omitted=0,flipped=0,missing=0;
    Poly chi={0,0,0,0,35,-84,70,-20};
    for(int n=1;n<=7;++n)for(int j=0;j<2*n;++j){
        auto r=chain(n,j,false);
        auto w=r;
        for(int k=0;k<n;++k)w[k]=add(mul(chi,r[k]),mul(derivative(chi),{1+k,2+j,1}));
        auto z=op(op(w,false),false);
        for(int i=0;i<2*n;++i){
            auto p=chain(n,i,true);
            Q bulk=0,l=0,m=0,h=0,target=int(i==j);
            for(int k=0;k<n;++k){
                bulk+=integral(mul(p[k],z[k]));
                l+=r[k][1]*p[k][0];
                if(k+1<n)m-=2*r[k+1][0]*p[k][0];
                h-=r[k][0]*p[k][1];
            }
            if(bulk!=target||l+m+h!=target)throw std::runtime_error("Jordan dual");
            rows++;
            omitted+=int(l+h!=target);flipped+=int(l+m-h!=target);missing+=int(l+m!=target);
        }
    }
    control(omitted>0&&flipped>0&&missing>0,"jump controls");
    std::cout<<"Jordan_pairs="<<rows<<" omitted_a1="<<omitted<<" reversed_prime="<<flipped
             <<" missing_prime="<<missing<<"\n";
}
}
