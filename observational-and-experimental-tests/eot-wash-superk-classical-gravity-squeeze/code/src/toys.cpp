// Pointwise parametric bootstrap for the profiled Lee statistic. No shared RNG state.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>
#include <sstream>
#include <thread>
#include <vector>
using namespace std;
using P=array<double,7>;
using Y=array<double,285>;
struct Row{double s,ds,y,dy,a,b,c,d;int j;} rows[285];
struct Model{char type;int r; P p;double chi; double c[285][6][3]; Y mean,sd;};
struct Data{Y y;P aux;bool square=false;};
bool normal=false;
struct System{P g{};P h[7]{};};
atomic<long> slow(0),calls(0);
double cost(const Model& m,const P& p,const Data& y,System* sys=nullptr,Model* gen=nullptr){
    double q=0;
    for(int i=0;i<7;i++){
        if(y.square && i>=3){
            q+=p[i];if(sys){sys->g[i]=.5;sys->h[i][i]=1e-10;}
            continue;
        }
        double t=p[i]-y.aux[i];q+=t*t;
        if(sys){sys->g[i]=t;sys->h[i][i]=1;}
    }
    const double z=p[0],e=p[1],g=1+p[2]*.005;
    for(int i=0;i<285;i++){
        const auto& row=rows[i];int j=row.j;
        double f=0,u=0,v=0,w=0,l=0;
        for(int k=5;k>=0;k--){
            const auto& c=m.c[i][k];
            v=v*z+2*u;u=u*z+f;l=l*z+w;w=w*z+c[1]+2*e*c[2];
            f=f*z+c[0]+e*(c[1]+e*c[2]);
        }
        double t=row.c*exp(row.d*(row.s+3.9+1.4*z)*.001);
        double off=y.square?sqrt(p[j]):p[j];
        double arg=.035*off*(row.b+t);
        double r=row.a+(1-row.a)*cos(arg), amp=g*r, ds=row.ds/1.4;
        double sigpart=ds*u*amp, inv=1/sqrt(row.dy*row.dy+sigpart*sigpart);
        double delta=(f*amp-y.y[i])*inv;
        q+=delta*delta; if(normal)q-=2*log(row.dy*inv);
        if(gen){gen->mean[i]=f*amp;gen->sd[i]=1/inv;}
        if(!sys)continue;
        double h=-delta*inv*inv*sigpart*ds;
        double da=inv*f+h*u, dr=-g*(1-row.a)*sin(arg);
        double deriv[4]={amp*(inv*u+h*v)+da*dr*.035*off*row.d*t*.0014,
                         amp*(inv*w+h*l),da*.005*r,da*dr*.035*(row.b+t)};
        double dsig[4]={amp*v+u*dr*.035*off*row.d*t*.0014,amp*l,u*.005*r,u*dr*.035*(row.b+t)};
        if(y.square)deriv[3]=off>1e-10?deriv[3]/(2*off):-.5*da*g*(1-row.a)*pow(.035*(row.b+t),2);
        int idx[4]={0,1,2,j};
        for(int a=0;a<4;a++){
            sys->g[idx[a]]+=deriv[a]*delta+(normal?dsig[a]*inv*inv*sigpart*ds:0);
            for(int b=0;b<=a;b++)sys->h[idx[a]][idx[b]]+=deriv[a]*deriv[b];
        }
    }
    return q;
}
double fit(const Model& m,const Data& y,P* fitted=nullptr){
    calls++;
    P p=m.p;
    for(int i=3;i<7;i++)p[i]=max(p[i],.35);
    if(y.square)for(int j=3;j<7;j++)p[j]*=p[j];
    double damping=.0001;
    System A;
    double q=cost(m,p,y,&A);
    for(int it=0;it<1500;it++){
        System H=A;
        // Stabilize nearly centred epochs. Leading positive residual curvature
        // is the data gradient divided by offset for an even quadratic response.
        if(y.square)for(int i=3;i<7;i++){
            if(p[i]==0 && H.g[i]>0){H.g[i]=0;H.h[i][0]=H.h[i][1]=H.h[i][2]=0;}
        }
        for(int i=3;i<7;i++)if(!y.square && p[i]>1e-12)
            H.h[i][i]+=max(0.,(A.g[i]-(p[i]-y.aux[i]))/p[i]);
        for(int i=0;i<7;i++){
            H.h[i][i]*=1+damping;
            for(int j=0;j<i;j++){
                double w=H.h[i][j]/H.h[j][j];
                for(int k=j+1;k<=i;k++)H.h[i][k]-=w*H.h[k][j];
                H.g[i]-=w*H.g[j];
            }
        }
        P t=p;
        for(int i=6;i>=0;i--){
            for(int j=i+1;j<7;j++)H.g[i]-=H.h[j][i]*H.g[j];
            H.g[i]/=H.h[i][i]; t[i]-=H.g[i];
            if(i>=3)t[i]=y.square?max(0.,t[i]):abs(t[i]);
        }
        System B;
        double next=cost(m,t,y,&B);
        if(next<=q){
            if(q-next<1e-9){if(fitted)*fitted=t;return next;}
            p=t;A=B;q=next;damping=max(1e-10,damping*.25);
        } else {
            if(damping>1e8){slow++;if(fitted)*fitted=p;return q;}
            damping*=8;
        }
    }
    slow++;if(fitted)*fitted=p;return q;
}
int main(int argc,char** argv){
    int n=stoi(argv[1]),nt=stoi(argv[2]);
    ifstream f("torque.csv");string s;getline(f,s);Data data{};
    for(int i=0;i<95;i++){
        getline(f,s);replace(s.begin(),s.end(),',',' ');istringstream a(s);string id;double z,d;
        a>>id>>z>>d;int k=stoi(id.substr(3,4));
        for(int h=0;h<3;h++){
            int b=i+95*h;auto& r=rows[b];r.s=z;r.ds=d;r.j=3+(k>=6400)+(k>=6800)+(k>=6900);
            a>>r.y>>r.dy;data.y[b]=r.y;
            r.a=array<double,3>{.376,.961,.722}[h];r.b=array<double,3>{5.046,3.579,2.717}[h];
            r.c=array<double,3>{.824,.979,.324}[h];r.d=array<double,3>{-1.216,-4.715,-2.862}[h];
        }
    }
    ifstream in("toys.in");int num;in>>num;
    if(!in||num!=23)return 1;
    cout<<"kernel,aux,R_um,qobs,n_each,kNewton,kR,pNewton,pR,CLs,slow,calls"<<endl;
    for(int h=0;h<3;h++){
        normal=false;vector<Model> grid(num);
        for(auto& m:grid){
            in>>m.type>>m.r; for(auto& x:m.p)in>>x; in>>m.chi;
            for(auto& row:m.c)for(auto& a:row)for(auto& x:a)in>>x;
            double a=cost(m,m.p,data,nullptr,&m),b=fit(m,data);
            if(!in||((abs(a-m.chi)>1e-7||abs(b-m.chi)>2e-6))){
                cerr<<setprecision(15)<<"station failure "<<m.type<<m.r<<" "<<m.chi<<" "<<a<<" "<<b<<endl;return 2;
            }
        }
        const Model& zero=grid[0];
        for(int style=0;style<2;style++){
          normal=style==1;
          if(normal)for(auto& m:grid){
              m.chi=fit(m,data,&m.p);
              if(abs(cost(m,m.p,data,nullptr,&m)-m.chi)>1.e-7)return 3;
          }
          for(auto& m:grid)for(int mode=0;mode<2;mode++){
            if(mode && (normal||h!=0||m.r!=37))continue;
            if(m.r<20||m.r>42-2*h)continue;
            double obs=m.chi-zero.chi;
            atomic<int> hit[2]{};vector<thread> pool;slow=0;calls=0;
            for(int w=0;w<nt;w++)pool.emplace_back([&,w]{
                for(int k=w;k<2*n;k+=nt){
                    int gen=k/n;const Model& t=gen?m:zero;
                    mt19937_64 rng(20261230ULL+1000000000ULL*h+1000000ULL*m.r+k);
                    normal_distribution<double> z;
                    Data y;y.square=mode;
                    for(int i=0;i<285;i++)y.y[i]=t.mean[i]+t.sd[i]*z(rng);
                    for(int j=0;j<7;j++){
                        y.aux[j]=(mode && j>0)?0:t.p[j]+z(rng);
                        if(j>=3)y.aux[j]=abs(y.aux[j]); // exact sign minimization
                    }
                    if(fit(m,y)-fit(zero,y)>=obs)hit[gen]++;
                }
            });
            for(auto& w:pool)w.join();
            cout<<setprecision(10)<<m.type<<","<<(mode?"gap":(normal?"normalized":"all"))<<","<<m.r<<","<<obs<<","<<n<<","<<hit[0]<<","<<hit[1]<<","<<hit[0]/double(n)<<","<<hit[1]/double(n)<<","<<hit[1]/double(hit[0])<<","<<slow<<","<<calls<<endl;
        }
        }
    }
}
