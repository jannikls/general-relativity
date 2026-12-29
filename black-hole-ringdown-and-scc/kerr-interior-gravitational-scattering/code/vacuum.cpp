// Axisymmetric vacuum characteristic evolution. Units M=1.
// Array order: h_theta,theta, h_theta,phi, h_phi,phi, F, b^theta, b^phi.
#include <array>
#include <vector>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <stdexcept>
using namespace std;
using V=array<double,6>;
using Grid=vector<V>;
V operator+(V a,const V& b){for(int i=0;i<6;i++)a[i]+=b[i];return a;}
V operator-(V a,const V& b){for(int i=0;i<6;i++)a[i]-=b[i];return a;}
V operator*(double x,V b){for(double& y:b)y*=x;return b;}
double sq(double x){return x*x;}
double det(const V& x){return x[0]*x[2]-x[1]*x[1];}
struct Jet {V x,u,v,t,ut,vt,tt;};
#include "rhs.hpp"
const double pi=acos(-1.);
int n,nv,nu,spin,amp;
double a,A,rp,C,kappa,du,dv,dt;
double angle(int i){return (i+.5)*dt;}
int ix(int j,int i){return n*j+i;}
template<class Fn> V rk(V x,double t,double h,Fn f){
    V k=f(x,t),l=f(x+(.5*h)*k,t+h/2),m=f(x+(.5*h)*l,t+h/2),r=f(x+h*m,t+h);
    return x+(h/6)*(k+2*l+2*m+r);
}
// Local interpolation weights on a five point stencil (up to fourth order).
V deriv(const Grid& g,int id,int j,int end,int stride,double h){
    int w=clamp(j-2,0,end-4)-j;
    V sum{};
    for(int k=w;k<=w+4;k++){
        double d=0;
        for(int p=w;p<=w+4;p++)if(p!=k){
            double v=1./(k-p);
            for(int q=w;q<=w+4;q++)if(q!=p && q!=k)v*=-double(q)/(k-q);
            d+=v;
        }
        sum=sum+d*g[id+k*stride];
    }
    return (1/h)*sum;
}
// Eighth order polar parity stencils, applied to coordinate components.
template<class Fn> V polar(Fn f,int i,bool second=false,bool geo=false){
    V base=f(i),out{};
    const double w[]={0,.8,-.2,4./105,-1./280};
    const double w2[]={0,1.6,-.2,8./315,-1./560};
    for(int k=1;k<=4;k++)for(int l:{-k,k}){
        int q=i+l;
        bool flip=q<0||q>=n;
        if(flip)q=(q<0?-1-q:2*n-1-q);
        V v=f(q);
        if(flip){
            if(geo) v[1]=2*(i+l<0?0:pi)-v[1];
            else {v[1]*=-1;v[4]*=-1;}
        }
        out=out+(second?w2[k]:(l>0?w[k]:-w[k]))*(v-base);
    }
    return (1/(second?dt*dt:dt))*out;
}
// Null geodesics transverse to a constant advanced-time Kerr horizon cut.
// Entries are r, latitude angle, ingoing V, ingoing azimuth offset, p_theta.
V geo_rhs(V g,double){
    double r=g[0],s=sin(g[1]),c=cos(g[1]),p=g[4];
    double S=r*r+sq(a*c),B=r*r+a*a,D=B-2*r,Y=sq(a*s)+p*p;
    double pr=Y/(B+sqrt(B*B-D*Y));
    return (1/S)*V{D*pr-B,p,-sq(a*s)+B*pr,a*(pr-1),-a*a*s*c};
}
V pullback(V g,V d){
    double r=g[0],s=sin(g[1]),c=cos(g[1]),S=r*r+sq(a*c);
    double B=r*r+a*a,L=d[2]-a*s*s*d[3],W=2*r/S;
    return {-sq(d[2])+2*L*d[0]+S*sq(d[1])+B*sq(s*d[3])+W*L*L,
            -a*s*s*(d[0]+W*L)+B*s*s*d[3],s*s*(B+W*a*a*s*s),1};
}
int exponent=7;
double profile(double t){return pow(1+t/5,-exponent)-exp(-1.5*t)*cos(4*t);}
double rate(double t){return -(exponent/5.)*pow(1+t/5,-exponent-1)+exp(-1.5*t)*(1.5*cos(4*t)+4*sin(4*t));}
Grid side,geos;
Grid initial(){
    Grid y((nv+1)*n);
    side.resize((2*nu+5)*n);geos.resize(side.size());
    vector<double> scale(n);
    for(int i=0;i<n;i++){
        double t=angle(i),s=sin(t),c=cos(t),S=rp*rp+sq(a*c);
        double h=A*s*s;
        auto optical=[&](V x,double v)->V{return {x[1],kappa*x[1]-sq(h*rate(v))*x[0]};};
        V rad{1,0};
        // Backward Raychaudhuri with a tail truncated at v=96.
        for(int j=80*n;j>=0;j--){
            if(j<=nv){
                double f=exp(2*h*profile(j*dv));
                y[ix(j,i)]={sq(rad[0])*S*f,0,sq(rad[0]*C*s)/(S*f),exp(kappa*j*dv)};
            }
            if(j>0)for(int k=0;k<4;k++)rad=rk(rad,(j-.25*k)*dv,-dv/4,optical);
        }
        if(!(rad[0]>0))throw runtime_error("initial caustic");
        scale[i]=sq(rad[0]);
        // Store b_v on v=0 in the last two state slots. The shift itself
        // is zero on this sheet. Rotation one-form set at the Kerr corner.
        double Om=a/C;
        double Lr=2*Om*rp*s*s-2*a*s*s*(S-2*rp*rp)/(S*C);
        y[i][4]=2*a*a*s*c/(S*y[i][0]);
        y[i][5]=(C/S)*Lr/y[i][2];
        V G{rp,t};
        geos[ix(2,i)]=G;
        for(int k=1;k<=2;k++)geos[ix(2-k,i)]=rk(geos[ix(3-k,i)],0,-du/2,geo_rhs);
        for(int k=3;k<=2*nu+4;k++)geos[ix(k,i)]=rk(geos[ix(k-1,i)],0,du/2,geo_rhs);
    }
    for(int k=0;k<=2*nu+4;k++)for(int i=0;i<n;i++){
        auto g=[&](int q){return geos[ix(k,q)];};
        V x=pullback(g(i),polar(g,i,false,true));
        for(int m=0;m<3;m++)x[m]*=scale[i];
        side[ix(k,i)]=x;
    }
    return y;
}
// Lobatto integration over pairs of v cells. The first fixed-point
// iteration is Euler size, subsequent iterations improve the stages.
template<class Fn,class Write>
void march(V x,Fn rhs,Write store){
    store(0,x);
    for(int j=0;j<nv;j+=2){
        V f=rhs(j,x),m=x+dv*f,e=x+(2*dv)*f;
        for(int k=0;k<5;k++){
            V g=rhs(j+1,m),h=rhs(j+2,e);
            m=x+(dv/12)*(5*f+8*g-h);
            e=x+(dv/3)*(f+4*g+h);
        }
        store(j+1,m);store(j+2,e);x=e;
    }
}
// Orthogonal cosine projection. Tensor trace-free parts carry a sin^2
// zero at each pole in the background spherical orthonormal frame.
vector<double> P0,P2;
void matrices(){
    for(int spin:{0,2}){
        auto& P=(spin?P2:P0); P.resize(n*n);
        vector<vector<double>> b;
        for(int k=0;k<=3*n/8-spin;k++){
            vector<double> w(n);
            for(int i=0;i<n;i++)
                w[i]=cos(k*angle(i))*(spin?sq(sin(angle(i))):1.);
            for(const auto& v:b){
                double c=0;
                for(int i=0;i<n;i++)c+=w[i]*v[i];
                for(int i=0;i<n;i++)w[i]-=c*v[i];
            }
            double d=0;for(double x:w)d+=x*x;
            for(double& x:w)x/=sqrt(d);
            for(int i=0;i<n;i++)for(int l=0;l<n;l++)P[i*n+l]+=w[i]*w[l];
            b.push_back(w);
        }
    }
}
void project(Grid& r){
    Grid tmp(n);
    for(int j=1;j<=nv;j++){
        for(int i=0;i<n;i++){
            const V& x=r[ix(j,i)];
            double s=sin(angle(i)),t=x[2]/(s*s);
            tmp[i]={.5*(x[0]+t),.5*(x[0]-t),x[1]/s,x[3]};
        }
        for(int i=0;i<n;i++){
            V v{};
            for(int l=0;l<n;l++){
                double p=P0[n*i+l],q=P2[n*i+l];
                v[0]+=p*tmp[l][0];v[1]+=q*tmp[l][1];
                v[2]+=q*tmp[l][2];v[3]+=p*tmp[l][3];
            }
            double s=sin(angle(i));
            r[ix(j,i)]={v[0]+v[1],s*v[2],s*s*(v[0]-v[1]),v[3]};
        }
    }
}
Grid rhs(Grid& y,int step,Grid* save=nullptr){
    int k=step+2;
    vector<Jet> jets(y.size());
    Grid res(y.size());
    for(int i=0;i<n;i++){
        for(int l=0;l<4;l++)y[i][l]=side[ix(k,i)][l];
        res[i]=deriv(side,ix(k,i),k,2*nu+4,n,du/2);
    }
    for(int j=0;j<=nv;j++)for(int i=0;i<n;i++){
        int id=ix(j,i);
        auto& z=jets[id];
        z.x=y[id];z.v=deriv(y,id,j,nv,n,dv);
        z.x[4]=z.x[5]=z.v[4]=z.v[5]=0;
        if(!(z.x[3]>0 && det(z.x)>0 && z.x[0]>0))
            throw runtime_error("metric signature at "+to_string(step)+" "+to_string(j)+" "+to_string(i));
    }
    auto angles=[&](int j,int i){
        Jet& z=jets[ix(j,i)];
        auto field=[&](int q){return jets[ix(j,q)].x;};
        z.t=polar(field,i);z.tt=polar(field,i,true);
        z.vt=polar([&](int q){return jets[ix(j,q)].v;},i);
    };
    for(int j=0;j<=nv;j++)for(int i=0;i<n;i++)angles(j,i);
    for(int i=0;i<n;i++){
        auto f=[&](int j,V v)->V{
            Jet z=jets[ix(j,i)];
            z.v[4]=v[2];z.v[5]=v[3];
            V w=shift(z);
            return {v[2],v[3],w[0],w[1]};
        };
        march(V{0,0,y[i][4],y[i][5]},f,[&](int j,V v){
            auto& z=jets[ix(j,i)];
            z.x[4]=v[0];z.x[5]=v[1];z.v[4]=v[2];z.v[5]=v[3];
        });
    }
    for(int j=0;j<=nv;j++)for(int i=0;i<n;i++){
        angles(j,i);
        if(save)(*save)[(step/2)*y.size()+ix(j,i)]=jets[ix(j,i)].x;
    }
    for(int i=0;i<n;i++){
        Jet z=jets[i];z.u=res[i];
        z.ut=polar([&](int q){return res[q];},i);
        V corner=torsion(z);
        auto f=[&](int j,V u){
            Jet w=jets[ix(j,i)];
            // Constant shear into the horizontal frame, undone on output.
            w.u=u-w.x[4]*w.t;
            return evo(w)+w.x[4]*w.vt;
        };
        march(res[i],f,[&](int j,V u){res[ix(j,i)]=u;});
        res[i][4]=corner[0];res[i][5]=corner[1];
    }
    project(res);
    return res;
}
Grid advance(const Grid& y,double h,const Grid& k){
    Grid r=y;for(size_t i=0;i<r.size();i++)r[i]=r[i]+h*k[i];return r;
}
void diagnostics(const Grid& data);
void run(){
    matrices();
    Grid y=initial(),data((nu+1)*y.size());
    for(int u=0;u<=nu;u++){
        Grid k=rhs(y,2*u,&data);
        if(u==nu)break;
        Grid tmp=advance(y,du/2,k),l=rhs(tmp,2*u+1);
        tmp=advance(y,du/2,l);Grid m=rhs(tmp,2*u+1);
        tmp=advance(y,du,m);Grid r=rhs(tmp,2*u+2);
        for(size_t i=0;i<y.size();i++)y[i]=y[i]+(du/6)*(k[i]+2*l[i]+2*m[i]+r[i]);
    }
    diagnostics(data);
}
int main(int argc,char** argv){
    try{
        if(argc==5 && string(argv[4])=="tidal")exponent=6;
        else if(argc!=4)throw runtime_error("milli-spin milli-amplitude N [tidal]");
        spin=stoi(argv[1]);amp=stoi(argv[2]);n=stoi(argv[3]);
        if(n<8||n>128||n%8||spin<=0||spin>999||amp<0||amp>500)throw runtime_error("invalid input");
        a=spin*.001;A=amp*.001;
        rp=1+sqrt(1-a*a);C=2*rp;kappa=(rp-1)/C;
        nu=n;nv=2*n;du=.10/nu;dv=2.4/nv;dt=pi/n;
        if(exponent==6){nv=6*n;du=.025/nu;dv=7.2/nv;}
        cout<<scientific<<setprecision(12);
        run();
    }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
#include "diagnostics.hpp"
