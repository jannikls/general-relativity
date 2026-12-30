// Ingoing, unspun, four-dimensional characteristic calculation.
// Reuse FLINT arithmetic, jets, harmonics and exact angular quadrature ONLY.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wreturn-type"
#define main unused_stationary_main
#include "bulk.cpp"
#undef main
#pragma clang diagnostic pop
namespace ingoing {
// order (h,x,y,v), h affine parameter, y=i phi. Bit 8 counts one slow derivative.
int freq[8],az[8],deg[8];
using Metric=array<array<J,4>,4>;
struct Space {
    S Ric[4][4],C[4][4],D[4][4],Cp[4][4],Dp[4][4];
    Space(Metric g,bool radial=false){
        CO(i)CO(j){
            J& u=g[i][j];
            LOOP(a,8){
                u.d[3].c[a+8]=freq[a]*u.a.c[a];
                LOOP(b,3)u.h[3][b].c[a+8]=u.h[b][3].c[a+8]=freq[a]*u.d[b].c[a];
            }
        }
        S inv[4][4],first[4][4][4],con[4][4][4];
        int dual[]={3,1,2,0};
        CO(i)inv[i][dual[i]].c[0]=1/g[i][dual[i]].a.c[0];
        for(int m=1;m<=15;m++)CO(i)CO(j){
            Q a;CO(l){SUB(b,m)a.add(g[dual[i]][l].a.c[b],inv[l][j].c[m-b]);}
            inv[i][j].c[m]=(0-a)*inv[i][dual[i]].c[0];
        }
        CO(i)CO(j)CO(k)first[i][j][k]=S(Q(1,2))*(g[i][j].d[k]+g[i][k].d[j]-g[j][k].d[i]);
        CO(i)CO(j)CO(k)CO(b)con[i][j][k].add(inv[i][b],first[b][j][k]);
        CO(i)CO(j){
            // direct contracted curvature with both derivative and connection products
            CO(k)CO(l)if(k!=i&&l!=j){
                S t=S(Q(1,2))*(g[k][j].h[i][l]+g[i][l].h[k][j]-g[i][j].h[k][l]-g[k][l].h[i][j]);
                CO(b){t.add(first[b][i][l],con[b][k][j]);t-=first[b][k][l]*con[b][i][j];}
                Ric[i][j].add(inv[k][l],t);
            }
            // sqrt(abs(g)) on the cut, stripped coordinate i
            D[i][j]=g[1][1].a*S(Q(4)/g[1][1].a.c[0])*inv[i][j];
            C[i][j]=con[0][i][j];
            if(!i){CO(k)C[i][j]-=con[k][j][k];}
        }
        if(!radial)return;
        // Transport the EH current off the cut using only the computed transverse jets.
        S invp[4][4],conp[4][4][4],tr;
        CO(i)CO(j){
            tr+=S(Q(1,2))*inv[i][j]*g[i][j].d[0];
            CO(a)CO(b)invp[i][j]-=inv[i][a]*g[a][b].d[0]*inv[b][j];
        }
        CO(i)CO(j)CO(k)CO(b){
            S fp=S(Q(1,2))*(g[b][j].h[0][k]+g[b][k].h[0][j]-g[j][k].h[0][b]);
            conp[i][j][k]+=invp[i][b]*first[b][j][k]+inv[i][b]*fp;
        }
        CO(i)CO(j){
            Dp[i][j]=tr*D[i][j]+g[1][1].a*S(Q(4)/g[1][1].a.c[0])*invp[i][j];
            Cp[i][j]=conp[0][i][j];
            if(!i){CO(k)Cp[i][j]-=conp[k][j][k];}
        }
    }
    Vec current(bool radial=false){
        Vec F(3);
        LOOP(i,3){
            int j=1<<((i+1)%3),k=1<<((i+2)%3);
            LOOP(a,16)if((a&j)&&!(a&k)){
                CO(b)CO(c)if(radial){
                    F[i]+=Dp[b][c].c[a]*C[b][c].c[15-a]+D[b][c].c[a]*Cp[b][c].c[15-a]
                        -Cp[b][c].c[a]*D[b][c].c[15-a]-C[b][c].c[a]*Dp[b][c].c[15-a];
                }else F[i]+=D[b][c].c[a]*C[b][c].c[15-a]-C[b][c].c[a]*D[b][c].c[15-a];
            }
        }
        return F;
    }
};
enum Component {Area, Twist, Grad, Curl, Gravity};
struct Mode{Component field;int mask,l; Q value;};
using Modes=vector<Mode>;
J harmonic(Jet u,int mask,Q c){
    int m=az[mask&7];
    J t;
    t.a.c[mask]=c*u[0];t.d[1].c[mask]=c*u[1];t.d[2].c[mask]=m*c*u[0];
    t.h[1][1].c[mask]=c*u[2];t.h[1][2].c[mask]=t.h[2][1].c[mask]=m*c*u[1];t.h[2][2].c[mask]=m*m*c*u[0];
    return t;
}
struct Cut{
    J W[3],Pi[3],A=J(1),k=J(Q(1,4));
    Metric g;
    Cut(Node& p,const Modes& modes){
        Q s=p.s,x=p.x;
        J S1(s,1,-2*x,-2),I(1/s,1,2*x/pw(s,2),2/pw(s,2)+8*x*x/pw(s,3));
        for(auto& u:modes){
            int a=u.mask,m=az[a&7];Q c=u.value;auto& h=p.Y(u.l,m);
            switch(u.field){
            case Area:A=A+harmonic(h.y,a,c);break;
            case Twist:Pi[1]=Pi[1]+harmonic(h.xp,a,c);Pi[2]=Pi[2]+harmonic(h.yp,a,c);break;
            case Grad:W[1]=W[1]+harmonic(h.yp,a,c);W[2]=W[2]+harmonic(h.xp,a,0-c);break;
            case Curl:W[1]=W[1]+harmonic(h.y,a,m*c);W[2]=W[2]+I*harmonic(h.yp,a,0-c);break;
            case Gravity:k=k+harmonic(h.y,a,c);break;
            }
        }
        g[0][3]=g[3][0]=J(1);g[1][1]=J(4)*A*I;g[2][2]=J(-4)*A*S1;
        for(int i:{1,2})g[i][3]=g[3][i]=J(-1)*g[i][i]*W[i];
        normal();
    }
    void normal(){
        // Fix kappa and normal connection irrespective of transverse extensions
        for(int a:{1,2}){
            J t=J(-2)*Pi[a];
            for(int b:{1,2}){
                J v;v.a=g[a][b].d[0];
                for(int c:{1,2})v.d[c]=g[a][b].h[0][c];
                t=t+J(-1)*v*W[b];
            }
            g[a][3].d[0]=t.a;
            for(int c:{1,2})g[a][3].h[0][c]=g[a][3].h[c][0]=t.d[c];
            g[3][a]=g[a][3];
        }
        J t=J(-2)*k+J(4)*(W[1]*Pi[1]+W[2]*Pi[2]);
        g[3][3].d[0]=t.a;
        for(int c:{1,2})g[3][3].h[0][c]=g[3][3].h[c][0]=t.d[c];
    }
    array<S,3> constraints(){
        Space r(g);
        array<S,3> res={r.Ric[3][3],r.Ric[3][1],r.Ric[3][2]};
        for(int b:{1,2}){
            res[0]+=2*W[b].a*r.Ric[3][b];
            for(int a:{1,2})res[a]+=W[b].a*r.Ric[b][a];
        }
        return res;
    }
};
bool used(int a){return (a&7)!=7;}
void solve(Modes& u,int order){
    // Solve the null and vector equations in order. All sources come from the metric.
    for(int stage:{0,1}){
        vector<array<S,3>> R;
        for(auto& p:angles)R.push_back(Cut(p,u).constraints());
        for(int a=1;a<7;a++)if(__builtin_popcount(a)==order){
            int m=az[a];
            for(int l=abs(m);l<=deg[a];l++){
                Q v,x,y,lambda=l*(l+1);
                LOOP(i,int(angles.size())){
                    Node& p=angles[i];auto& h=p.Y(l,-m);
                    Q b=R[i][1].c[8+a],c=R[i][2].c[8+a];
                    v+=p.w*h.y[0]*R[i][0].c[8+a];
                    x+=p.w*(h.yp[0]*b-h.xp[0]*c);
                    y+=p.w*(-m*h.y[0]*b-h.y[1]*c);
                }
                if((l+m)%2){v=0;x=0;}else y=0; // reflection-even metric
                if(!l){assert(!v);continue;}
                Q n=norm(l,m);
                if(stage==0){
                    if(v)u.push_back({Grad,8+a,l,4*v/(n*lambda)});
                }else{
                    assert(!v);
                    if(x)u.push_back({Gravity,8+a,l,x/(n*lambda)});
                    if(y){
                        if(l==1){assert(freq[a]);u.push_back({Twist,a,l,y/(n*lambda*freq[a])});}
                        else u.push_back({Curl,8+a,l,-2*y/(n*lambda*(lambda-2))});
                    }
                }
            }
        }
    }
    Node off(7,11);
    for(auto& r:Cut(off,u).constraints())LOOP(i,16)if(__builtin_popcount(i&7)<=order&&r.c[i]){
        cerr<<"constraint "<<i<<" "<<r.c[i]<<endl;abort();
    }
}
// Complete all ten vacuum equations at the cut. For angular derivatives of gamma'
// extract the exact polynomial after clearing coordinate factors.
void complete(const Modes& u){
    vector<Node> nodes;
    for(int j=1;j<=18;j++)nodes.emplace_back(j,23);
    vector<Cut> cuts;Vec x;
    for(auto& p:nodes){cuts.emplace_back(p,u);x.push_back(p.x);}
    Mat weights=lagrange(x);
    for(int it=0;it<5;it++){
        for(auto& cut:cuts){
            Space r(cut.g);
            for(int a:{1,2})for(int b:{1,2})cut.g[a][b].d[0]+=4*r.Ric[a][b];
        }
        for(int a:{1,2})for(int b:{1,2})LOOP(mask,16)if(used(mask)){
            int pow2=6-(abs(az[mask&7])%2);
            Vec poly(x.size());
            LOOP(i,int(x.size())){
                Q t=cuts[i].g[a][b].d[0].c[mask]*pw(nodes[i].t,pow2);
                LOOP(j,int(x.size()))poly[j].add(t,weights[i][j]);
            }
            assert(!poly.back());
            LOOP(i,int(x.size())){
                Q d;for(int j=int(x.size())-1;j>=1;j--)d=d*x[i]+j*poly[j];
                J& v=cuts[i].g[a][b];
                v.h[0][1].c[mask]=v.h[1][0].c[mask]=d/pw(nodes[i].t,pow2)+pow2*x[i]*v.d[0].c[mask]/nodes[i].s;
                v.h[0][2].c[mask]=v.h[2][0].c[mask]=az[mask&7]*v.d[0].c[mask];
            }
        }
        for(auto& c:cuts)c.normal();
    }
    Vec xs,change(3);for(auto t:x)xs.push_back(t*t);
    auto quad=lagrange(xs);int index=0;
    for(auto& c:cuts){
        auto baseline=Space(c.g).current();
        for(int it=0;it<5;it++){
            Space r(c.g);
            for(int i:{1,2,3}){
                c.g[3][i].h[0][0]-=2*r.Ric[0][i];
                c.g[i][3]=c.g[3][i];
            }
            for(int i:{1,2})c.g[i][i].h[0][0]+=c.g[i][i].a*r.Ric[0][0];
        }
        Space r(c.g,true);assert(baseline==r.current());
        Q weight;LOOP(j,int(xs.size()))weight+=quad[index][j]/(2*j+1);
        auto d=r.current(true);LOOP(i,3)change[i]+=weight*d[i];++index;
        CO(i)CO(j)LOOP(b,16)if(used(b)&&r.Ric[i][j].c[b]){
            cerr<<"Ric "<<i<<" "<<j<<" "<<b<<" "<<r.Ric[i][j].c[b]<<endl;abort();
        }
    }
    for(auto& y:change)if(y){cerr<<"radial drift "<<y<<endl;abort();}
}
Vec test(vector<string> legs,array<int,3> rates,bool vary){
    Modes u;
    LOOP(a,8){az[a]=deg[a]=freq[a]=0;LOOP(i,3)if(a&(1<<i)){
        Id t(legs[i]);az[a]+=t.m;deg[a]+=t.l;freq[a]+=rates[i];
    }}
    assert(!freq[7]&&!az[7]);
    LOOP(i,3){
        Id t(legs[i]);
        u.push_back({t.odd?Twist:Area,1<<i,t.l,transfer(t)/(t.odd?-4:1)});
    }
    cerr<<"solve "<<legs[0]<<" "<<legs[1]<<" "<<legs[2]<<" "<<rates[0]<<endl;
    solve(u,1);
    if(vary){
        for(int a:{3,5,6}){
            bool odd=false;LOOP(i,3)if(a&(1<<i))odd^=legs[i][0]=='B';
            u.push_back({odd?Twist:Area,a,deg[a],Q(11-3*a,13)});
        }
    }
    solve(u,2);
    complete(u);
    Vec total(3);
    for(auto& p:angles){
        auto f=Space(Cut(p,u).g).current();
        LOOP(i,3)total[i]+=p.w*f[i];
    }
    if(vary)return total;
    cout<<"vacuum18";
    for(auto s:legs)cout<<" "<<s;
    for(auto w:rates)cout<<" "<<w;
    for(auto q:total)cout<<" "<<q;
    cout<<endl;return total;
}
}
int main(){
    M=15;flint_set_num_threads(1);init();
    for(array<int,3> w:{array<int,3>{1,3,-4},array<int,3>{3,-2,-1}}){
        for(auto row:vector<vector<string>>{{"E22","E2-2","B30"},{"E20","E22","B3-2"},{"B21","B2-1","B30"},
                {"E22","E3-1","B2-1"},{"E22","E4-2","B30"},{"E22","E3-1","B4-1"}}){
            auto fixed=ingoing::test(row,w,false);
            assert(fixed==ingoing::test(row,w,true));
        }
    }
    flint_cleanup_master();
}
