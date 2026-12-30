// Sphere-wise ordered jet bounds for the wave-gauge equations of the radiation calculation.
// Native stdout records the common probes. The full cover has a separate ledger.
#include <certified/arb_core.hpp>
#include <fstream>
#include <iostream>
#include <sstream>
using namespace certified;
using R=Arb;
constexpr int N=4;
R hi(R x){return upper(abs(x));}
R mx(R a,R b){return a>b?a:b;} // exact real endpoints only
R mn(R a,R b){return a<b?a:b;}
R hyp(R a,R b){return upper(sqrt(a*a+b*b));}
R read(std::istream &in){std::string s;in>>s;require(bool(in),"short atlas");return R(s);}
struct J {
    ArbPoly p;
    J(long x=0){arb_poly_set_si(p.v,x);}
    J(const R& x){set(0,x);}
    R operator[](int i)const{R a;arb_poly_get_coeff_arb(a.v,p.v,i);return a;}
    void set(int i,R v){arb_poly_set_coeff_arb(p.v,i,v.v);}
    friend J operator+(const J&a,const J&b){J c;arb_poly_add_series(c.p.v,a.p.v,b.p.v,N,precision);return c;}
    friend J operator-(const J&a,const J&b){J c;arb_poly_sub_series(c.p.v,a.p.v,b.p.v,N,precision);return c;}
    friend J operator*(const J&a,const J&b){J c;arb_poly_mullow(c.p.v,a.p.v,b.p.v,N,precision);return c;}
    friend J operator/(const J&a,const J&b){J c;require(b[0].disjoint_from_zero(),"jet denominator");arb_poly_div_series(c.p.v,a.p.v,b.p.v,N,precision);return c;}
    J deriv()const{J c;arb_poly_derivative(c.p.v,p.v,precision);return c;}
};
struct Patch{
    R t,h;
    J a,n;
    void load(std::istream& in){
        t=read(in)/512;h=read(in)/512;
        for(auto f:{&a,&n})for(int j=0;j<=260;j++)f->set(j,read(in));
        require(a[0].finite() && n[0].finite(),"atlas");
    }
    J expand(const J& f,R u,J x,bool shift=false)const{
        J src,b,c;
        arb_poly_shift_right(src.p.v,f.p.v,shift?1:0);
        arb_poly_taylor_shift(b.p.v,src.p.v,u.v,precision);
        arb_poly_truncate(b.p.v,N);
        R rad=lower(1-hi(u));require(rad>0,"disk");
        R tail=R("2e-72");
        for(int i=0;i<N;i++){b.set(i,inflate(b[i],upper(tail)));tail=tail/rad;}
        J y=3*x*x/h;y.set(0,0);
        arb_poly_compose_series(c.p.v,b.p.v,y.p.v,N,precision);
        return c;
    }
};
struct Geometry{R x,A,B,F,G,b,D,M,Krad,H,Jscalar;};
Geometry geometry(const Patch& p,R u){
        J x;R X;
        arb_sqrtpos(X.v,((p.t+p.h*u)/3).v,precision);
        x.set(0,X);x.set(1,1);
        J a=p.expand(p.a,u,x),n=p.expand(p.n,u,x);
        J t=3*x*x,d=1-a,m=t*n-(3+a)/2,F=m/d,G=a/d,b=x*n/d;
        J A=(d+m-t*n/3)/d,B=(1-x*x*n)/d;
        J D=3*((3+a)/2-(t-1)*n)/(4*d),M=D*(3+a)/(3*d);
        J rz2=(1-t*n/3)*(1-t*n/3)/(1+x*x*(2*D*d*d*(3+a)/(3*d)-a*a));
        require(rz2[0]<R(11)/10,"spin bound");
        auto dz=[&](J f){return A*f.deriv();};
        J bp=dz(b),bo=B*n/d,fp=dz(F),gp=dz(G),diff;
        if(arb_is_zero(p.t.v)){
            J div=p.expand(p.a,u,x,true);
            diff=B*3*x*(n-3*div/(2*p.h))/d;
        }else diff=B*(F-G)/x;
        J Kr=D-M-F*G+bp+bo;
        J H=fp+2*diff-x*bp,J0=bp+2*bo-x*(A*b+x*bp);
        return {X,A[0],B[0],F[0],G[0],b[0],D[0],M[0],Kr[0],H[0],J0[0]};
}
using Pair=std::pair<int,int>;
// Symmetric covariant components in an orthonormal Frobenius basis.
// For a covector take just the first slot.
bool current(const Geometry& g,bool vec,int k,R loss,R slope,R fluid,R growth,int angular=0,int temporal=0){
    auto [x,A,B,F,G,b,D,M,K,H,J]=g;
    R theta=x*b-1,r=F+2*G,sq2=sqrt(R(2)),sq3=sqrt(R(3));
    std::vector<Pair> ij;
    int pos[4][4]={};
    for(int i=0;i<4;i++)for(int j=i;j<(vec?i+1:4);j++){
        pos[i][j]=pos[j][i]=int(ij.size());ij.emplace_back(i,j);
    }
    int n=int(ij.size()),m=5*n+(vec?0:4);
    auto weight=[&](int i,int j){return (vec||i==j)?R(1):sq2;};
    using Matrix=std::vector<std::vector<R>>;
    auto zero=[](int k){return Matrix(k,std::vector<R>(k));};
    auto action=[&](int l,int a,int sign){
        Matrix T=zero(n);
        for(int k=0;k<n;k++){
            auto [i,j]=ij[k];
            auto add=[&](int u,int v){
                if(u==a || u==l){
                    int w=u==a?l:a, id=vec?w:pos[w][v];
                    T[k][id]=T[k][id]-(u==a?1:sign)*weight(i,j)/weight(w,v);
                }
            };
            add(i,j);
            if(!vec)add(j,i);
        }
        return T;
    };
    Matrix Z=zero(m),h=zero(n),boost=action(0,1,1);
    for(int i=0;i<n;i++){
        Z[i][n+i]=6;
        for(int j=0;j<n;j++)
            h[i][j]=H*boost[i][j]+(vec && i==j?J:R(0));
    }
    Matrix constraint=zero(m);
    for(int a=0;a<4;a++){
        Matrix T=action(0,a?a:1,1),rot=a>1?action(a,1,-1):zero(n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            T[i][j]=(a==0?b:(a==1?F:G))*T[i][j]+b*rot[i][j];
            if(vec && i==j && a<2)T[i][j]=T[i][j]+(a==0?theta:b);
            if(!k && !vec){
                auto [p,q]=ij[i];
                if(p==a)constraint[q][j]=constraint[q][j]+(a==0?-1:1)*T[i][j]/(6*weight(p,q));
                if(q==a && p!=q)constraint[p][j]=constraint[p][j]+(a==0?-1:1)*T[i][j]/(6*weight(p,q));
            }
            R v=2*(a==0?-1:1)*T[i][j];
            if(i==j && a<2)v=v+(a==0?theta-r:2*b);
            Z[n+i][(a+1)*n+j]=v;
            if(a>0){
                Z[(a+1)*n+i][j]=-x*K*rot[i][j]/6;
                if(i==j)Z[(a+1)*n+i][(a+1)*n+i]=a==1?-A:-B;
            }
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            if(a<2)h[i][j]=h[i][j]+(a==0?theta-r:2*b)*T[i][j];
            for(int k=0;k<n;k++)if(!arb_is_zero(T[i][k].v) && !arb_is_zero(T[k][j].v))
                h[i][j]=h[i][j]+(a?1:-1)*T[i][k]*T[k][j];
        }
    }
    R ric[4]={-2*D,2*D/3,2*D/3,2*D/3};
    if(vec){
        for(int i=0;i<4;i++)h[i][i]=h[i][i]+ric[i];
    }else{
        R rr[4][4];
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)
            rr[i][j]=rr[j][i]=i==0?(j==1?4*D/3-2*M:M+D/3):(i==1?D-M:2*M);
        for(int k=0;k<n;k++){
            auto [i,j]=ij[k];
            h[k][k]=h[k][k]+4*D*(i==0?R(-1):R(1)/3)-ric[i]-ric[j]
                      -2*(i?1:-1)*(j?1:-1)*rr[i][j];
            if(i==j)for(int z=0;z<4;z++)h[k][pos[z][z]]=h[k][pos[z][z]]+2*rr[i][z];
        }
        int f=5*n;
        for(int i=0;i<4;i++){
            int k=pos[0][i],w=pos[i][i];
            Z[n+w][f]=4*D*4*sq3*(i?R(1)/3:R(1))/24;
            if(!i)continue;
            R dr=(i==1?F:G)-r/3;
            Z[n+k][f+i]=-4*D*4*sq2/24;
            Z[f][n+w]=-4/sq3;
            Z[f+i][f+i]=-dr;
            Z[f+i][k]=-8*dr/(6*sq2);
            Z[f+i][n+k]=-8/sq2;
            Z[f+i][(i+1)*n]=4;
        }
        Z[f][f+1]=Z[f+1][f]=-slope/sq3;
    }
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++)Z[n+i][j]=h[i][j]/6;
        Z[n+i][2*n+i]=Z[n+i][2*n+i]+slope;
        Z[2*n+i][n+i]=slope;
    }

    if(!vec)for(int i=0;i<5*n;i++)for(int j=5*n;j<m;j++){
        Z[i][j]=Z[i][j]/fluid; Z[j][i]=Z[j][i]*fluid;
    }
    int start=k?n:0,dim=m-start;
    R mu=mn(lower(A),lower(B));
    R delta=growth+k*mu-loss-A/2-B+slope*x;
    if(!vec)for(int j=0;j<4;j++)for(int i=0;i<4;i++){
        int id=(i+1)*n+pos[i][j],tr=(j+1)*n+pos[i][i];
        constraint[j][id]=constraint[j][id]+(i?1:-1)/weight(i,j);
        constraint[j][tr]=constraint[j][tr]-(i?R(1):R(-1))/2;
    }
    R mult=0,rat=0;
    if(angular){
        R rz=upper(sqrt(R(11)/10));
        R rad=R("0.41");
        // Use the area radius directly, including at the regular centre.
        R den=(1+G)*(1+G)+x*x*(2*M-G*G);
        require(den>0,"denominator");rad=upper(x/sqrt(den));
        rat=upper(6*rad/(angular-rz*sqrt(R(6)))); mult=60;
    }
    if(temporal){rat=R(6)/temporal;mult=60;}
    ArbMat Q(dim,dim),L(dim,dim);
    for(int i=start;i<m;i++)for(int j=start;j<=i;j++){
        R v=(i==j?delta:R(0))-(Z[i][j]+Z[j][i])/2;
        if(!vec)for(int h=0;h<4;h++)v=v+(k?12:3)*constraint[h][i]*constraint[h][j];
        if(i==j && i<n)v=v+mult;
        if(angular && i==j && i>=3*n && i<5*n)v=v-mult*rat*rat;
        if(temporal && i>=n && i<3*n && j>=n && (i-j)%n==0)
            v=v-mult*rat*rat*(i>=2*n?-x:R(1))*(j>=2*n?-x:R(1));
        int a=(i+dim-2*n)%dim,c=(j+dim-2*n)%dim;
        Q.set(a,c,v);Q.set(c,a,v);
    }
    return arb_mat_cho(L.v,Q.v,precision);
}
std::vector<Patch> load(){
#ifdef __APPLE__
    std::ifstream in("fields");
#else
    std::ifstream in("fields");
#endif
    std::vector<Patch> tab(28);R t=0;
    for(int j=0;j<28;j++){
        Patch& p=tab[j];p.load(in);
        if(j==12||j==17){require(arb_equal(t.v,(R(1)/2).v),"join");t=1;}
        require(arb_equal(p.t.v,t.v)&&(j>=12&&j<17?p.h<0:p.h>0),"patch");
        t=p.t+p.h*4/5;
    }
    require(t>3,"light cover");
    return tab;
}

R slope(R x,int which){
    // Linear interpolation, constant extension just beyond the light face.
    const int knots[]={0,10,25,40,52,68,80,90,100};
    const int v[][9]={{0,-16,-18,-7,0,10,35,80,180},
                      {0,-20,-16,-8,0,12,40,75,140},
                      {0,-18,-16,-6,0,12,34,72,160}};
    auto at=[&](R u){
        R z=100*u;
        for(int i=1;i<9;i++)if(!(z>knots[i]))
            return (v[which][i-1]+(z-knots[i-1])*(v[which][i]-v[which][i-1])/(knots[i]-knots[i-1]))/10;
        return R(v[which][8])/10;
    };
    R ans=hull(at(lower(x)),at(upper(x)));
    for(int i=0;i<9;i++)if((100*x-knots[i]).contains_zero())ans=hull(ans,R(v[which][i])/10);
    return ans;
}

bool mutate=false;
int cell(const std::vector<Patch>& tab,int j,int i,int count,int mask) {
    auto &p=tab[j];
    R u=hull(R(i),R(i+1))*4/(5*count);
    if(p.t+p.h*u>3)return 0;
    Geometry g=geometry(p,u);
    R z=inflate(slope(g.x,1),upper(R(1)/1000));
    int todo=0;
    for(int k=0;k<4;++k)if(mask&(1<<k)){
        bool ok=current(g,k%2,0,0,z,R(1),mutate?R(-100):R(k<2?8900:8450)/1000,k<2?0:16,0);
        if(!ok)todo|=1<<k;
    }
    if(!todo)return 1;
    require(count<8192 && !mutate,"current growth");
    int a=cell(tab,j,2*i,2*count,todo);
    return a+cell(tab,j,2*i+1,2*count,todo);
}
int main(int argc,char** argv){
    try{
        require(argc==3,"bits and mutation");
        Precision use(std::stoi(argv[1]));
        mutate=std::string(argv[2])=="mutate";
        auto t=load();
        int n=0,skip=0;
        for(int j=0;j<28;++j){
            int sum=0;
            for(int i=0;i<32;++i){
                int s=cell(t,j,i,32,15);
                skip+=s==0;sum+=s;
            }
            n+=sum;
            std::cout<<"PATCH "<<j<<" "<<sum<<"\n";
        }
        require(n>880 && skip==11,"coverage");
        std::cout<<"PASS growth "<<precision<<" 8900 8450 metric generator "<<n<<" leaves\n";
    }catch(const std::exception&ex){std::cerr<<ex.what()<<"\n";return 1;}
}
