// Independent BL Christoffel integration in (t,r,u=cos(theta),phi), Mino time.
#include <algorithm>
// Compile with GMP. Straight-line series graph, coefficient by coefficient.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <iomanip>
#include <cassert>
#include <vector>
using namespace std;
using Real=mpf_class;
constexpr int N=56;
struct Node {
    char op;
    int i,j;
    array<Real,N+1> c;
};
vector<Node> graph;
struct Expr {
    int k;
    Expr(char op,int i=0,int j=0): k(graph.size()){graph.push_back({op,i,j,{}});}
    Expr(const Real &x):Expr('c'){graph[k].c[0]=x;}
    Real &operator[](int n) const {return graph[k].c[n];}
    Real eval(const Real &h,bool derivative=false)const{
        Real x=0;
        for(int i=N;i>=int(derivative);--i){
            x*=h;
            if(derivative)x+=i*(*this)[i];else x+=(*this)[i];
        }
        return x;
    }
    Real zero(Real h)const{
        for(int i=0;i<10;i++) h-=eval(h)/eval(h,true);
        assert(abs(eval(h))<Real("1e-88"));
        return h;
    }
};
Expr operator+(Expr a,Expr b){return Expr('+',a.k,b.k);}
Expr operator-(Expr a,Expr b){return Expr('-',a.k,b.k);}
Expr operator*(Expr a,Expr b){return Expr('*',a.k,b.k);}
Expr operator/(Expr a,Expr b){return Expr('/',a.k,b.k);}
void expand(int n){
    Real tmp;
    for(auto &v: graph){
        auto &x=graph[v.i].c,&y=graph[v.j].c;
        Real &r=v.c[n];
        switch(v.op){
            case '+': r=x[n]+y[n]; break;
            case '-': r=x[n]-y[n]; break;
            case '*':
                r=x[0]*y[n];
                for(int l=1;l<=n;l++){tmp=x[l]*y[n-l];r+=tmp;}
                break;
            case '/':
                r=x[n];
                for(int l=1;l<=n;l++){tmp=v.c[n-l]*y[l];r-=tmp;}
                r/=y[0];break;
        }
    }
}
int main(){
    mpf_set_default_prec(384);
    Real spin,en,lz,q,apo,h;
    if(!(cin>>spin>>en>>lz>>q>>apo>>h)) return 1;
    graph.reserve(160);
    Expr a(spin),aa(Real(spin*spin)),one(Real(1)),two(Real(2));
    Expr t('v'),r('v'),u('v'),ph('v'),T('v'),R('v'),U('v'),F('v'),I('v'),J('v');
    r[0]=apo; U[0]=sqrt(q);
    Real dragging=(2*apo*en-spin*lz)/(apo*apo-2*apo+spin*spin);
    F[0]=lz+spin*dragging; T[0]=apo*apo*en+2*apo*(en+dragging);
    Expr H=r*r+aa,D=H-r-r,S=r*r+aa*u*u,s=one-u*u,w=T-a*s*F,W=w/S;
    // instantaneous covariant momenta reconstructed from the velocities
    Expr E=(T-two*r*W)/S,L=s*(H*F-two*a*r*W)/S;
    Expr X=W-E,Y=two*R*(E-(r-one)*X)/D;
    Expr accT=two*(((r+one)*R+aa*u*U)*E+R*X+r*Y),accF=two*u*U*L/(s*s)+a*Y;
    // half derivatives of the Killing block contracted against (T,F), plus
    // half derivatives of Sigma times the meridional velocity form
    Expr M=R*R/D+U*U/s;
    Expr radial=r*(M+s*F*F)+(S-two*r*r)*W*W;
    Expr lat=u*(aa*M-H*F*F-two*r*aa*W*W+(two+two)*a*r*F*W);
    Expr accR=(r-one)*R*R/D+D*radial/S,accU=s*lat/S-u*U*U/s;
    Expr norm=(S*M+two*r*w*W+H*s*F*F-T*T)/(S*S);
    Expr car=(U*U+u*u*L*L)/s+aa*(one-E*E)*u*u;
    array<Expr,10> state={t,r,u,ph,T,R,U,F,I,J};
    array<Expr,10> deriv={T,R,U,F,accT,accR,accU,accF,u*u,u*u/s};
    Real time=0,quarter=0,im=0,jm=0,drift=0;
    for(int steps=0;steps<20000;steps++){
        for(int n=0;n<N;n++){
            expand(n);
            for(int j=0;j<10;j++)state[j][n+1]=deriv[j][n]/(n+1);
        }
        assert(T[0]>0 && s[0]>0 && D[0]>0);
        drift=max({drift,Real(abs(norm[0]+1)),Real(abs(E[0]-en)),Real(abs(L[0]-lz)),Real(abs(car[0]-q))});
        if(quarter==0 && U.eval(h)<0){
            Real d=U.zero(h);
            assert(0<d && d<=h);
            quarter=time+d;
            im=I.eval(d)/quarter;jm=J.eval(d)/quarter;
        }
        if(steps && R.eval(h)>=0){
            Real d=R.zero(h),b=time+d;
            assert(0<d && d<=h && quarter>0);
            Real gamma=t.eval(d)/b+spin*spin*en*(im-I.eval(d)/b);
            Real phi=ph.eval(d)/b+lz*(jm-J.eval(d)/b);
            cout<<setprecision(100)<<b<<" "<<quarter<<" "<<gamma<<" "<<phi<<" "<<r.eval(d)<<" "<<drift<<" "<<R.eval(d,true)<<"\n";
            return 0;
        }
        for(auto v:state)v[0]=v.eval(h);
        time+=h;
    }
    return 2;
}
