// Third-order Taylor jets. T is the parameter along which we differentiate, r.
// All input intervals are represented by Arb balls. No finite differences.
#include "balls.hpp"
struct J {
    B a[4];
    J(long x=0):a{B(x),0,0,0}{}
    J(const B&x):a{x,0,0,0}{}
    B& operator[](int i){return a[i];}
    const B& operator[](int i)const{return a[i];}
};
J operator+(const J&x,const J&y){J z;for(int i=0;i<4;i++)z[i]=x[i]+y[i];return z;}
J operator-(const J&x,const J&y){J z;for(int i=0;i<4;i++)z[i]=x[i]-y[i];return z;}
J operator-(const J&x){return J(0)-x;}
J operator*(const J&x,const J&y){J z;for(int i=0;i<4;i++)for(int j=0;j<=i;j++)z[i]=z[i]+x[j]*y[i-j];return z;}
J operator/(const J&x,const J&y){J z;for(int i=0;i<4;i++){B t=x[i];for(int j=1;j<=i;j++)t=t-y[j]*z[i-j];z[i]=t/y[0];}return z;}
J root(const J&x){J z;z[0]=root(x[0]);for(int i=1;i<4;i++){B v=x[i];for(int j=1;j<i;j++)v=v-z[j]*z[i-j];z[i]=v/(2*z[0]);}return z;}
J dr(const J&x){J z;for(int j=0;j<3;j++)z[j]=(j+1)*x[j+1];return z;}
struct Z { J x,y; };
Z operator+(const Z&a,const Z&b){return {a.x+b.x,a.y+b.y};}
Z operator-(const Z&a,const Z&b){return {a.x-b.x,a.y-b.y};}
Z operator-(const Z&a){return {-a.x,-a.y};}
Z operator*(const Z&a,const Z&b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
Z operator*(const J&a,const Z&b){return {a*b.x,a*b.y};}
Z cj(const Z&a){return {a.x,-a.y};}
Z operator/(const Z&a,const Z&b){auto t=a*cj(b);auto z=(b*cj(b)).x;return {t.x/z,t.y/z};}
Z dr(const Z&z){return {dr(z.x),dr(z.y)};}
struct Row { Z a,b; };
Row operator+(const Row&p,const Row&q){return {p.a+q.a,p.b+q.b};}
Row operator*(const J&t,const Row&p){return {t*p.a,t*p.b};}
Z wedge(const Row&p,const Row&q){return p.a*q.b-p.b*q.a;}
struct Result {B shift,rem,W,tau;};
// e=1/n, c=C/n, l=lambda/n, s=omega/n. h=r-1. Compare W/n^2 and s^2-(l^2-A b^2 s^2)U.
Result potential(J A,J Q,J e,J c,J l,J s,J r){
    r[1]=1;
    J q=Q*Q,D=1-q,h=r-1,d=h*h+A-D,S=r*r+A,v=D+h,Y=s/D,L=l-c;
    J T=d+D*(D+2*h+1), st=D*S, F=st*st+q*A*d,rt=root(d);
    J K=-2*D*D*D*h-6*D*D*h*h-2*D*D*h*d-2*D*D*h+2*D*D*d-4*D*h*h*h-
         2*D*h*h*d-2*D*h*h+4*D*h*d+2*D*d*d+D*d+h*h*d-d*d;
    J a=Y*(2*d*(2*T-q*d)*L*L+4*d*(3*T-2*q*d)*(2*c/3)*L+
          8*D*e*e*(-D*h*h+D*d-2*h*h*h-h*h+3*h*d+d)-8*Y*Y*(F*T+q*A*d*st));
    J br=d*L*(L*L+2*c*L+2*e*e)+4*Y*Y*(Q*e*K-F*L);
    J bi=Y*(-2*d*Q*v*L*L-4*(h*(T+D*d)+D*d)*e*L-4*D*d*Q*e*e+8*Q*v*F*Y*Y);
    J f=Y*(-2*(T-2*q*d)*L*L+4*d*Q*e*L-8*q*Y*Y*(F-A*st));
    Z M{rt*br,rt*bi}; J E=d*f;
    J B0=4*q*A*Y*Y,X=l*l-B0, zz=2*c/3, gs=zz-2*Q*e;
    J raw=16*q*s*s*e*e*e*e+L*L*(X-c*c+2*e*e)*(X-c*c+2*e*e)-B0*(X*X-(2*c*c-gs*gs)*X-gs*(3*zz*zz-2*e*e)*l+117*zz*zz*zz*zz/16-3*zz*zz*e*e-3*e*e*e*e);
    J residual=(M*cj(M)).x-a*E-d*d*d*raw;
    for(int i=0;i<4;i++)require(residual[i].good() && residual[i].zeroIn(),"det residual");
    require(((M*cj(M)).x-a*E)[0].pos(),"flux inertia");
    J k=l*l-4*q*A*Y*Y,U=d/(S*S),t=root(k*U/(s*s)),R=1-t*t;
    J sign=(l[0]*s[0]).pos()?-1:1;
    J N=(T+q*d)/(D*S)-sign*l/s*rt/S, beta=2*Q*v*rt/(D*S);
    Row p0{{1,0},{sign,0}},d0{{-N,-sign*beta},{sign*N,-beta}};
    J c1=(2-t)*(1+t), c2=2+t;
    Row p=c1*p0+(-c2)*d0, j=c1*d0+(-c2*R)*p0;
    auto pairing=[&](Row x,Row z){
        return ((E*x.a-M*x.b)*cj(z.a)+(a*x.b-cj(M)*x.a)*cj(z.b)).x;
    };
    J b0=pairing(p,p),b1=2*pairing(p,j),b2=pairing(j,j);
    require(!b1[0].zeroIn(),"branch switch");
    require((b1*b1-4*b0*b2)[0].pos(),"discriminant");
    J disc=root(b1*b1-4*b0*b2);
    J tau=(-2*b0)/(b1+(b1[0].pos()?disc:-disc));
    p=p+tau*j;
    require(pairing(p,p)[0].zeroIn(),"null residual");
    Z m{3*e*h/(2*S),-Y*(T+q*d)/S},n{2*Q*Y*v*rt/S,(c-l)*rt/S},o{n.x,(c+l)*rt/S};
    J H=e*d/S;
    auto next=[&](Row x)->Row{
        return {H*dr(x.a)+x.a*m+x.b*o,H*dr(x.b)+x.a*n-x.b*m};
    };
    Row b=next(p),z=next(b);
    Z det=wedge(p,b);
    require((det*cj(det)).x[0].pos(),"singular chart");
    Z a1=wedge(p,z)/det,a0=wedge(z,b)/det;
    Z W=-a0-J(B(1)/4)*(a1*a1)+(H/2)*dr(a1);
    require(W.y[0].good() && W.y[0].zeroIn() && W.x[0].good(),"reality consistency");
    return {(W.x-s*s+k*U)[0],(W.x-s*s+(k-c*c)*U)[0],W.x[0],tau[0]};
}
int main(int argc,char**argv){
    prec=argc>1?stoi(argv[1]):256;
    cout<<"Arb / FLINT "<<flint_version<<" prec="<<prec<<" order=3\n";
    // RN eigenvalue sequences. Closed extension includes the limiting face.
    J e=box(0,dyad(1,24));
    for(int branch:{1,-1})for(int inv:{2,5,6,10,100}){
        Result x=potential(0,5*e/2,e,B(3)/5,branch,B(1)/inv,3);
        cout<<"RN e=[0,2^-24] l="<<branch<<" kappa="<<inv*inv<<" shift="<<x.shift.str()
            <<" rem="<<x.rem.str()<<" W/n^2="<<x.W.str()<<" tau="<<x.tau.str()<<endl;
        require((x.shift-B(1)/100).pos() && (B(1)/50-x.shift).pos(),"uniform witness");
    }
    for(int branch:{1,-1}){
        Result x=potential(0,5*e/3,e,B(9)/10,branch,B(1)/10,3);
        cout<<"RN c=9/10 e=[0,2^-24] l="<<branch<<" kappa=100 shift="<<x.shift.str()<<" W/n^2="<<x.W.str()<<endl;
        require((x.W-B(1)/500).pos(),"forbidden sign reversal");
    }
    // Nonzero rotation and both signs. Closed high frequency tubes.
    e=box(0,dyad(1,32));
    for(int branch:{1,-1})for(int inv:{2,5,6,10,100}){
        Result x=potential(B(1)/4,B(1)/2,e,3*e,branch,B(1)/inv,3);
        cout<<"KN e=[0,2^-32] l="<<branch<<" n/omega="<<inv<<" shift="<<x.shift.str()<<" W/n^2="<<x.W.str()<<endl;
        require((dyad(1,10)-x.shift).pos() && (dyad(1,10)+x.shift).pos(),"fixed charge tube");
    }
    for(int sign:{1,-1})for(int inv:{2,5,6,10,100}){
        J h=dyad(1,24);
        auto r=potential(0,5*h/2,h,B(3)/5,sign,B(1)/inv,3);
        require(arb_rel_accuracy_bits(r.shift.a)>120,"RN endpoint");
        for(long w:{20,2000}){
            J a=B(1)/w;
            auto p=potential(B(1)/4,B(1)/2,a,3*a,sign*root(B(229)/9),1,B(2)+B(inv)/10);
            require(arb_rel_accuracy_bits(p.W.a)>120,"finite comparison");
        }
    }
    cout<<"PASS all tubes\n";
    return 0;
}
