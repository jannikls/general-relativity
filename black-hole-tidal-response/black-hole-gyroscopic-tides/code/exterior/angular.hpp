#include "geometry.hpp"
struct Mon{int field,l,r;};
struct Mode{
    int w,m,d;bool odd;
    vector<Mon> basis;
    Mat rows;
    Mode(int degree,int charge,bool vectorMode):w(degree),m(charge),d(degree),odd(vectorMode){
        int spin[]={0,0,0,-1,1,-2,0,2,0,0,-1,1};
        for(int i=odd?V:U;i<(odd?K0:V);i++){
            int b=m+spin[i];
            for(int j=abs(b);j<=w;j+=2)basis.push_back({i,(j+b)/2,(j-b)/2});
        }
    }
    void place(Geometry& g,int mask,int stride,int n,int t,const Vec& coeff)const{
        for(int i=0;i<int(basis.size());i++)if(coeff[i].v!=inf){
            auto [f,l,r]=basis[i];
            g.put(g.f[f],mask*stride+n,coeff[i]*power(t,l+r),w+(f>=V)-n*s,l,r,t);
        }
    }
    void fill(Geometry& g,int mask,int stride,int t)const{
        for(int n=0;n<stride;n++){
            place(g,mask,stride,n,t,rows.at(n));
            g.evaluate(mask,n,stride);
        }
    }
};
using Key=tuple<int,int,bool>;
// Gauge on the unit sphere: write angular perturbation as eta*Omega
// plus S, with S supported on the two plane coordinates alone.
struct Indicial{
    Mat flat[3],gauge;
    int pts;
    Indicial(const Mode& a){
        pts=a.d/2+3;
        for(int t=2;t<2+pts;t++){
            Geometry g(1,t);g.bg(1);
            for(int i=a.odd?8:0;i<(a.odd?11:8);i++){
                Vec grad=g.diff(g.out[i]);Vec b[3];
                for(auto [f,l,r]:a.basis){
                    J u=g.f[f];
                    Q v=power(t,l+r),dl=Q(l)/t,dr=Q(r)/t;
                    Q d0=grad[u.v.id]+dl*grad[u.d[1].id]+dr*grad[u.d[2].id]+dl*(dl-Q(1)/t)*grad[u.dd[1][1].id]+dr*(dr-Q(1)/t)*grad[u.dd[2][2].id]+dl*dr*grad[u.dd[1][2].id];
                    Q d1=grad[u.d[0].id]+dl*grad[u.dd[1][0].id]+dr*grad[u.dd[2][0].id],d2=grad[u.dd[0][0].id],j=int(f>=V);
                    b[0].push_back(v*(d0+j*(d1+j*d2)));b[1].push_back(v*(d1+2*j*d2));b[2].push_back(v*d2);
                }
                FOR(j)flat[j].push_back(std::move(b[j]));
            }
            Vec G[4];
            for(auto [f,l,r]:a.basis){
                Q v=power(t,l+r),z=0;
                Q S[2][2]={{int(f==LL),Q((f==LR)-(f==T))/2},{Q((f==LR)-(f==T))/2,int(f==RR)}};
                Q d[]={Q(l)/t,Q(r)/t},adv[2],tr=(2+h)*int(f==T);
                for(int i=0;i<2;i++){
                    adv[i]=2*d[1-i]-t*t*(d[0]+d[1]);
                    if(f==(a.odd?B:L)+i)z=adv[i]-(h+2)*t;
                    for(int j=0;j<2;j++)tr+=S[i][j]*(2*(i!=j)-t*t);
                }
                G[0].push_back(v*z);G[1].push_back(v*tr);
                for(int i=0;i<2;i++){
                    Q div=d[i]*int(f==T);
                    for(int j=0;j<2;j++)div+=(adv[j]-(h+3)*t)*S[i][j];
                    G[2+i].push_back(v*div);
                }
            }
            for(int i=0;i<(a.odd?1:4);i++)gauge.push_back(std::move(G[i]));
        }
        Vec fix,rot;
        for(auto [f,l,r]:a.basis){
            fix.push_back(f==(a.odd?V:C)?moment(max(l,r)):Q(0));
            rot.push_back((int(f==L)-int(f==R))*moment(max(l,r)));
        }
        if(!a.m||(!a.odd&&abs(a.m)==1))gauge.push_back(fix);
        if(!a.odd&&!a.m)gauge.push_back(rot);
    }
};
