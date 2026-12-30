// Quadratic Maxwell action on a deformed static electric background.
// Use three ambient coordinates a=X+iY, b=X-iY, c=Z in R^(3+h).
#include "fields.hpp"
using Ex=array<int,3>;
struct Poly : map<Ex,Q> {
    Poly()=default;
    Poly(Q q){(*this)[{0,0,0}]=q;}
    Poly(int n):Poly(Q(n)){}
    Poly diff(int i)const{
        Poly r;for(auto& [x,v]:*this)if(x[i]){
            auto y=x; y[i]--;r[y]+=x[i]*v;
        }
        return r;
    }
    friend Poly operator+(Poly x,const Poly& y){
        for(auto& [e,v]:y)x[e]+=v;
        return x;
    }
    friend Poly operator*(const Poly& x,const Poly& y){
        Poly r;for(auto& [a,v]:x)for(auto& [b,w]:y)
            r[{a[0]+b[0],a[1]+b[1],a[2]+b[2]}]+=v*w;
        return r;
    }
    friend Poly operator-(Poly x,const Poly& y){return x+Poly(-1)*y;}
    Q avg()const{
        Q r;
        for(auto& [e,v]:*this)if(e[0]==e[1]&&e[2]%2==0){
            Q t=moment(e[0]);
            for(int j=1;j<=e[2];j+=2)t=t*j/(h+2+2*e[0]+j);
            r+=v*t;
        }
        return r;
    }
};
Poly coord(int j){Poly r;Ex e{};e[j]=1;r[e]=1;return r;}
const Poly x[]={coord(0),coord(1),coord(2)};
using Form=array<Poly,3>;
int mate(int i){return i==2?2:1-i;}
int metric(int i,int j){return j==mate(i)?(i==2?1:2):0;}
Q dot(const Form& a,const Form& b){
    Poly r;
    FOR(i)FOR(j)r=r+a[i]*b[j]*(Poly(metric(i,j))-x[i]*x[j]);
    return r.avg();
}
// Round sphere codifferential of y*dV. Differentiate before restricting.
Form curlcurl(const Poly& y,const Form& V){
    Form r;
    FOR(j)FOR(i){
        Poly f=y*(V[j].diff(i)-V[i].diff(j)),euler;
        FOR(k0)euler=euler+x[k0]*f.diff(k0);
        r[j]=r[j]-metric(i,mate(i))*f.diff(mate(i))+x[i]*(Poly(h+1)*f+euler);
    }
    return r;
}
Q lambda(int j){return (j+1)*(j+h);}
Form project(Form a,int target){
    for(int j:{0,2,4})if(j!=target){
        Q L=j?lambda(j):0;
        Form b=curlcurl(1,a);
        FOR(i)a[i]=Poly(((target?lambda(target):0)-L).inv())*(b[i]-Poly(L)*a[i]);
    }
    return a;
}
constexpr int len=15;
using M=array<Q,len>;
M operator+(M a,const M& b){for(int i=0;i<len;i++)a[i]+=b[i];return a;}
M operator*(const Q& a,M b){for(auto& t:b)t=a*t;return b;}
M operator*(const M& a,const M& b){
    M c;for(int n=0;n<len;n++)for(int j=0;j<=n;j++)c[n]+=a[j]*b[n-j];
    return c;
}
M deriv(M a,Q w){for(int j=0;j<len;j++)a[j]=a[j]*(w-j*s);return a;}
M coeff(const Mode& m,bool radial){
    M out;
    for(int n=0;n<len;n++)for(size_t i=0;i<m.basis.size();i++){
        auto [f,l,r]=m.basis[i];auto& u=m.rows[n][i];
        if(f>C||r!=0||l!=m.w){assert(u.v>=4);continue;}
        out[n]+=u*(f==U?2*k:f==A?(radial?-1:1):h/2-(radial?0:1));
    }
    return out;
}
M Rad,S;
M maxwell(M a,int w,int J){return deriv(Rad*deriv(a,w),w+h-1)+(-lambda(J))*(S*a);}
M solveA(int w,int J,const M& src,Q init=0){
    M a;
    for(int n=0;n<len;n++){
        Q q=w-s*n,den=q*(q+h-1)-lambda(J);
        Q u=src[n]-maxwell(a,w,J)[n];
        if(!n&&w==J+1){assert(u.v>=4);a[n]=init;}
        else a[n]=u/den;
        assert(a[n].v>=-1&&maxwell(a,w,J)[n].cut>=3);
    }
    auto v=maxwell(a,w,J);
    for(int n=0;n<len;n++)assert((v[n]-src[n]).v>=3);
    return a;
}
int main(){
    depth=len;
    auto& e=field("E22");auto& ee=field("E22_E22",&e,&e);
    M r=coeff(e,true),q=coeff(e,false);
    auto finite=[](const M& field,int degree){
        for(int n=0;n<len;n++)assert(field[n].v>=(n>degree));
    };
    finite(r,2);finite(q,2);
    M rr=coeff(ee,true)+r*r,qq=coeff(ee,false)+q*q;
    finite(rr,4);finite(qq,4);
    // Rad=e^(2kP0)(1-z^2)^(h/s), S=Rad/(1-z^2)
    Rad[0]=1;
    for(int n=0;n<len;n++){
        for(int j=1;j<=n;j++)Rad[n]+= -2*(j%2?k:h/s)*Rad[n-j]/n;
        S[n]=Rad[n]+(n>=2?S[n-2]:0);
    }
    M a=solveA(3,2,M{},1),ap=deriv(a,3);
    for(int n=0;n<len;n++)assert(a[n].str()==(n==0||n==3?"1":n==1||n==2?"3":"0"));
    Poly Y=x[0]*x[0];Form V={0,Poly(-1)*x[1]*x[2],x[1]*x[1]};
    Form P={0,Y*V[1],Y*V[2]},D=curlcurl(Y,V);
    Q norm=dot(P,P);assert((norm-moment(4)).v>=5);
    M I=(-norm)*(Rad*rr*ap*ap+Q(-9)*(S*qq*a*a));
    M f=Rad*r*ap,g=S*q*a;
    M subtract,ev,ct;Q rP,rD,gram;
    Q ta,tb,tc;
    cout<<"{\"grams\":[";
    for(int j:{0,2,4}){
        auto p=project(P,j),d=project(D,j);
        Q A=dot(P,p),B0=dot(P,d),C0=dot(D,d);
        ta+=A;tb+=B0;tc+=C0;
        assert((B0-dot(D,p)).v>=5);
        for(auto y:{p,d}){
            Form z=curlcurl(1,y);
            FOR(i)z[i]=z[i]-Poly(j?lambda(j):Q(0))*y[i];
            FOR(i)for(auto& [exp,v]:z[i])assert(v.v>=5);
        }
        cout<<(j?",":"")<<"[\""<<A.str()<<"\",\""<<B0.str()<<"\",\""<<C0.str()<<"\"]";
        if(!j){
            assert(B0.v>=5&&C0.v>=5);
            I=I+(2*A)*(f*r*ap);
        }else{
            M source=Q(-1)*deriv(f,4+h);
            M U0=solveA(5,j,A*source+B0*g);
            M U1=solveA(5,j,B0*source+C0*g);
            finite(U0,5);finite(U1,5);
            if(j==2){
                M u=solveA(5,j,source),v=solveA(5,j,g);
                rP=u[2].coeff(-1);rD=v[2].coeff(-1);
                gram=(C0-24*B0+144*A).coeff(1);
                subtract=Q(2)*( (rP*A+rD*B0)*(f*ap)+(rP*B0+rD*C0)*(g*a) );
                Q orth=C0-B0*B0/A;
                assert(orth.v==1 && (rP+rD*B0/A).v>=1);
                ev=(2*orth)*(g*v);
                ct=(2*orth*rD)*(g*a);
                for(int n=0;n<len;n++){
                    Q H0=n>=2?a[n-2]/h:Q(0);
                    assert((u[n]-rP*H0).v>=0&&(v[n]-rD*H0).v>=0);
                    assert((U0[n]-A*u[n]-B0*v[n]).v>=2);
                    assert((U1[n]-B0*u[n]-C0*v[n]).v>=2);
                    assert((u[n]+B0*v[n]/A).v>=0);
                }
            }
            I=I+Q(-2)*(f*deriv(U0,5)+g*U1);
        }
    }
    assert((ta-norm).v>=5&&(tb-dot(P,D)).v>=5&&(tc-dot(D,D)).v>=5);
    I=Q(-1)*I;
    Q raw=I[9].coeff(1),v2=subtract[7].coeff(2);
    assert(subtract[7].v>=2);
    cout<<"],\"rP\":\""<<rP.str()<<"\",\"rD\":\""<<rD.str()<<"\",\"gram\":\""<<gram.str()<<"\",\"rawPrime\":\""<<raw.str()<<"\",\"v2\":\""<<v2.str()<<"\",\"I0\":[";
    for(int n=2;n<len;n++)I[n]+= -subtract[n-2]/h;
    Q H,Hm;
    for(int n=0;n<len;n++){
        cout<<(n?",":"")<<"\""<<I[n].str()<<"\"";
        assert(I[n].v>=0);
        if(n!=9){Q c=I[n].coeff(0)/(9-n);H+=c;Hm+=(n%2?c:-c);}
        if(n>=9)assert(I[n].v>=1);
    }
    Q sym=(Hm-H)/8,ms=(raw/8-v2/6-H)/4;
    Q b=(ms/4+Q(76)*288/4725)/(-144);
    for(int n=0;n<len;n++)assert((ev[n]-(n>=2?ct[n-2]/h:Q(0))).v>=1);
    assert(ev[9].v>=1&&ct[7].v>=2);
    Q delta=(ev[9].coeff(1)/8-ct[7].coeff(2)/6)/4;
    Q phys=ms-delta;
    cout<<"],\"evPrime\":\""<<ev[9].str(1)<<"\",\"ct2\":\""<<ct[7].str(2)<<"\",\"delta\":\""<<delta.str()<<"\",\"projected\":\""<<phys.str()<<"\",\"H\":\""<<H.str()<<"\",\"Hm\":\""<<Hm.str()<<"\",\"Iprime\":\""<<I[9].str(1)<<"\",\"order\":"<<I[9].cut<<",\"sym\":\""<<sym.str()<<"\",\"ms\":\""<<ms.str()<<"\",\"b\":\""<<b.str()<<"\"}"<<endl;
}
