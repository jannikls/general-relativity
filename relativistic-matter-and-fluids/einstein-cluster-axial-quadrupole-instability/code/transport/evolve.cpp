// Implicit midpoint for the coupled odd l=2 equations. Mechanical variables.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using Vec=vector<double>;
static void check(bool b){if(!b)throw runtime_error("numerical or input check");}
static double sq(double x){return x*x;}
struct LU{
    int n;
    vector<map<int,double>> a;
    vector<int> end,ind,offset,diag;
    Vec value,inv;
    explicit LU(int n_): n(n_),a(n),end(n),inv(n){
        for(int i=0;i<n;++i)add(i,i,1);
    }
    void add(int i,int j,double z){
        if(!z)return;
        a[i][j]+=z;end[j]=max(end[j],i);
    }
    void factor(){
        for(int i=0;i<n;i++){
            check(abs(a[i][i])>1.e-10); inv[i]=1/a[i][i];
            for(int j=i+1;j<=end[i];j++){
                auto it=a[j].find(i);
                if(it==a[j].end())continue;
                double b=(it->second*=inv[i]);
                for(auto p=a[i].upper_bound(i);p!=a[i].end();++p)add(j,p->first,-b*p->second);
            }
            offset.push_back(int(ind.size()));
            for(auto &p:a[i]){
                if(p.first==i){diag.push_back(ind.size()); continue;}
                ind.push_back(p.first);value.push_back(p.second);
            }
        }
        offset.push_back(int(ind.size()));
    }
    void solve(Vec& x){
        for(int i=0;i<n;i++){
            double t=x[i];
            for(int j=offset[i];j<diag[i];j++)t-=value[j]*x[ind[j]];
            x[i]=t;
        }
        for(int i=n-1;i>=0;i--){
            double t=x[i];
            for(int j=diag[i];j<offset[i+1];j++)t-=value[j]*x[ind[j]];
            x[i]=t*inv[i];
        }
    }
};
struct Grid{
    double r,m,al,d,packet,a,b,k,dy,vol,ac,fac=0,om=0,A=0,g0=0,L=0;
    int c,s,t,g;
};
struct Mode{ double u,v,f,z; int lo,hi,start; };
struct Stencil{double G,H,O,su,cv,tv;};
double b2(double x){
    x=abs(x);
    return x<.5?.75-x*x:(x<1.5?.5*sq(1.5-x):0);
}
double b3(double x){
    x=abs(x);
    return x<1?2./3-sq(x)+.5*x*x*x:(x<2?pow(2-x,3)/6:0);
}
int main(int argc,char** argv){
    check(argc==4);
    ifstream in(argv[1],ios::binary);
    auto read=[&](){double x;in.read(reinterpret_cast<char*>(&x),8);check(in.good()&&isfinite(x));return x;};
    int n=read(),N=read(); double sig=read(),dt=stod(argv[2]),h=dt/2; int nm=read(),na=read(),no=read();
    int steps=lround(stod(argv[3])/dt),sample=lround(8/dt);
    check(n>100&&N>=8&&dt>0&&sample>0);
    vector<Grid> g(n);
    int nf=0;
    for(auto &p:g){
        p.r=read();p.m=read();p.al=read();p.d=read();p.packet=read();
        p.a=4*sq(p.r);p.b=sq(p.al/sq(p.r));p.k=sqrt(1-2*p.m/p.r);
        p.c=nf++;p.s=nf++;p.t=nf++;
        p.g=-1;
        if(!sig&&p.d>0){p.g=nf;nf+=8;}
    }
    LU mat(nf);
    Vec x(nf),y(nf);
    auto A=[&](int i,int j,double t){mat.add(i,j,-h*t);};
    for(int i=0;i<n-1;i++){
        auto &p=g[i], &q=g[i+1];
        p.dy=(q.r-p.r)*.5*(1/(q.k*q.al)+1/(p.k*p.al));
        p.ac=sq(q.r+p.r);p.vol=i?(p.dy+g[i-1].dy)/2:p.dy;
        A(p.t,q.s,1/p.dy);A(p.t,p.s,-1/p.dy);
        if(!i)continue;
        auto &l=g[i-1];
        A(p.c,p.s,1);
        A(p.s,p.t,p.a/p.vol/p.ac);A(p.s,l.t,-p.a/p.vol/l.ac);
        A(p.s,p.c,-p.a*p.b);
    }
    // Cold W,T,S and the graph jet (g,zeta,X,P-L q_x D)
    for(int i=1;i<n-1;i++){
        auto &p=g[i],&l=g[i-1];int j=p.g;
        if(j<0)continue;
        double r=p.r,u=p.m/r,w=u/sq(p.k),e=1/sqrt(1-w),al=p.al;
        double L=r*e*sqrt(w),om=al*sqrt(w)/r,ap=al/e;
        double hx=-2*p.k*(1-w)*om/r,hll=(1-w)*om/L;
        double hxx=sq(al/r)*(p.d*(1+2*w)+w*(1-6*u))/ap;
        double f=2*p.d/e,K=f*L;
        p.fac=K;p.om=om;p.A=ap;p.g0=al*f;p.L=L;
        for(int b=0;b<8;b+=2){A(j+b,j+b+1,om);A(j+b+1,j+b,-om);}
        for(auto q:{&l,&p}){
            A(j,q->t,-L*.5/q->ac);A(j+2,q->t,-.5/q->ac);
            double c=al*f*.5;
            A(q->t,j,c*(2*om+L*hll));A(q->t,j+2,c*L*om);
            A(q->t,j+5,-c*L*hx);
        }
        A(l.t,j+5,K*om/l.dy);A(p.t,j+5,-K*om/p.dy);
        A(p.c,j+5,K*om);A(p.s,j+4,p.a*p.b*K);
        A(j+2,j+1,hll);A(j+3,j,-hll);
        for(int b=0;b<2;b++){
            A(j+2+b,j+4+b,hx);
            A(j+4+b,j+6+b,ap);
            A(j+6+b,j+4+b,-hxx);
        }
        A(j+6,j+1,-hx);A(j+7,j,hx);
        A(j+6,p.c,L*al/pow(r,4));A(j+6,j+4,-K*L*al/pow(r,4));
        A(j+7,p.s,-L*om/(al*p.a));
        x[j+5]=p.packet;
    }
    vector<Mode> modes;
    vector<Stencil> st;
    // Warm radial Fourier and angular-action response. Form Schur complement once.
    for(int k=0;k<no;k++){
        double wr=read(),om=read(),L=read(),fH=read(),fL=read();
        vector<array<double,6>> orb(na);
        for(auto &q:orb)for(auto &z:q)z=read();
        int lo=int(orb.back()[0]*N)-3,hi=int(orb.front()[0]*N)+3;
        check(lo>0&&hi<n-1);
        for(int m=-nm;m<=nm;m++){
            double nu=om+m*wr,z=h*nu,f=1/(1+z*z),init=0;
            Vec G(hi-lo+1),H(hi-lo+1);
            for(auto &q:orb){
                double rad=q[0]*N,phi=m*q[1]-q[2],c=q[5]*cos(phi),s=q[5]*sin(phi);
                init+=q[4]*s;
                for(int i=int(rad)-2;i<=int(rad)+1;i++){
                    G[i-lo]+=c*b3(rad-i-1);
                    H[i-lo]-=s*q[3]*b2(rad-i-.5);
                }
            }
            int start=st.size();
            modes.push_back({0,(nu*fH+fL)*init,f,z,lo,hi,start});
            for(int i=lo;i<hi;i++){
                auto &p=g[i];
                double O=nu*G[i-lo]+H[i+1-lo]/g[i+1].vol-H[i-lo]/p.vol;
                double su=h*L*fL*H[i-lo]/p.a;
                double cv=-h*L*fH*H[i-lo]*p.b;
                double tv=-h*L*(fH*O+fL*G[i-lo])/p.ac;
                st.push_back({G[i-lo]/p.dy,H[i-lo]/p.vol,O/p.dy,su,cv,tv});
            }
            for(int i=lo;i<hi;i++){
                auto &a=st[start+i-lo];
                for(int l=lo;l<hi;l++){
                    auto &b=st[start+l-lo];
                    auto put=[&](int row,double val){
                        if(!val)return;
                        double scale=h*f*val;
                        mat.add(row,g[l].s,-scale*z*b.su);
                        mat.add(row,g[l].c,scale*b.cv);
                        mat.add(row,g[l].t,scale*b.tv);
                    };
                    put(g[i].c,a.H); put(g[i].t,a.O);
                }
            }
        }
    }
    mat.factor();
    cout<<"t,curl,shear,center_curl,inner_curl,constraint,jet,projection,Gnorm,jet_scale,core34,core34shear\n"<<setprecision(13);
    for(int k=0;k<=steps;k++){
        if(k%sample==0){
            Vec C(n),G(n),H(n),P(n);
            for(auto &m:modes){
                auto *b=st.data()+m.start;
                for(int i=m.lo;i<m.hi;i++,b++){
                    G[i]+=b->G*m.u;
                    H[i]+=b->H*m.v;
                }
            }
            double curl=0,shear=0,probe=0,inner=0,con=0,jet=0,dot=0,gn=0,jp=0,core=0,cores=0;
            for(int i=1;i<n-1;i++){
                auto &p=g[i];
                C[i]=x[p.c];
                int j=p.g;
                if(j<0)continue;
                C[i]-=p.fac*x[j+4];
                H[i]=p.fac*p.A*x[j+6];
                G[i-1]+=.5*p.g0*(2*x[j+1]+p.L*x[j+3]);
                G[i]+=.5*p.g0*(2*x[j+1]+p.L*x[j+3]);
                P[i]=x[j+6]+p.L*x[p.s]/(p.a*p.al);
            }
            for(int i=1;i<n-1;i++){
                auto &p=g[i], &q=g[i+1];
                if(p.r>=8)break;
                double res=(x[q.c]-x[p.c])/p.dy-x[p.t]-G[i];
                con+=p.dy*res*res;gn+=p.dy*sq(G[i]);
                double Z=C[i]*p.al/pow(p.r,4),Q=H[i]/(16*acos(-1.)*p.al*sq(p.r));
                double dx=p.al*p.vol;
                if(p.r<3)inner+=sq(Z)*dx;
                if(p.r>=3&&p.r<4.8){
                    if(p.r<4){core+=sq(Z)*dx;cores+=sq(Q)*dx;}
                    curl+=sq(Z)*dx; shear+=sq(Q)*dx;dot+=p.packet*Z*dx;
                    if(abs(p.r-3.95223)<.5/N)probe=Z;
                    int j=p.g;
                    if(j>=0){
                        auto &l=g[i-1];
                        jp+=sq(P[i])*dx;jet+=sq((x[q.g]-x[l.g]-(q.L-l.L)*x[j+2])*p.k*N/2+P[i])*dx;
                    }
                }
            }
            check(isfinite(curl+shear+inner+con+jet));
            cout<<k*dt<<","<<sqrt(curl)<<","<<sqrt(shear)<<","<<probe<<","<<sqrt(inner)<<","<<sqrt(con)<<","<<sqrt(jet)<<","<<dot<<","<<sqrt(gn)<<","<<sqrt(jp)<<","<<sqrt(core)<<","<<sqrt(cores)<<"\n";
        }
        if(k==steps)break;
        y=x;
        for(auto &m:modes){
            double v=h*m.f*(m.v-m.z*m.u);
            auto *b=st.data()+m.start;
            for(int i=m.lo;i<m.hi;i++,b++){
                y[3*i]-=b->H*v;
                y[3*i+2]-=b->O*v;
            }
        }
        mat.solve(y);
        for(auto &m:modes){
            double u=m.u,v=m.v;
            auto *b=st.data()+m.start;
            for(int i=m.lo;i<m.hi;i++,b++){
                u+=b->su*y[3*i+1];
                v+=b->cv*y[3*i]+b->tv*y[3*i+2];
            }
            m.u=2*m.f*(u+m.z*v)-m.u;
            m.v=2*m.f*(v-m.z*u)-m.v;
        }
        for(int i=0;i<nf;i++)x[i]=2*y[i]-x[i];
    }
}
