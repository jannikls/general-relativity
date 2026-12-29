#include <grproof/arb_core.hpp>
#include <fstream>
#include <iostream>
#include <sstream>
using namespace grproof;
using namespace std;
using Z=Acb;
using R=Arb;
using V=vector<Z>;
using Mat=vector<V>;
int n=145, ell=2, m=10, nc=3;
R omega;

R maximum(R a,R b){R c; arb_max(c.v,a.v,b.v,precision);return upper(c);}
R norm(const AcbPoly& p,int j=0){
    R sum;
    for(;j<acb_poly_length(p.v);j++){
        R a; acb_abs(a.v,p.v->coeffs+j,precision);
        arb_add(sum.v,sum.v,a.v,precision);
    }
    return upper(sum);
}
// A prefix and an l1 bound on all higher coefficients.
struct P {
    AcbPoly p;
    R tail;
    P()=default;
    P(Z z){set(0,z);}
    P(int z):P(Z(z)){}
    void set(int j,Z z){acb_poly_set_coeff_acb(p.v,j,z.v);}
    Z at(int i)const{Z z;acb_poly_get_coeff_acb(z.v,p.v,i);return z;}
    R size()const{return upper(norm(p)+tail);}
    friend P operator+(const P&a,const P&b){
        P c;acb_poly_add(c.p.v,a.p.v,b.p.v,precision);
        c.tail=upper(a.tail+b.tail);return c;
    }
    friend P operator-(const P&a,const P&b){
        P c;acb_poly_sub(c.p.v,a.p.v,b.p.v,precision);
        c.tail=upper(a.tail+b.tail);return c;
    }
    friend P operator*(const P&a,const P&b){
        P c;
        acb_poly_mul(c.p.v,a.p.v,b.p.v,precision);
        c.tail=upper(norm(c.p,n+1)+a.tail*b.size()+norm(a.p)*b.tail);
        acb_poly_truncate(c.p.v,n+1);
        return c;
    }
    P inv()const{
        P c;
        acb_poly_inv_series(c.p.v,p.v,n+1,precision);
        AcbPoly tmp;
        acb_poly_mul(tmp.v,p.v,c.p.v,precision);
        Z z;acb_poly_get_coeff_acb(z.v,tmp.v,0);
        acb_poly_set_coeff_acb(tmp.v,0,(z-1).v);
        R beta=(1-norm(tmp)-tail*c.size())/c.size();
        require(beta>0,"Wiener inverse");
        c.tail=upper((norm(tmp,n+1)+tail*c.size())/beta);
        return c;
    }
};
R readball(istream& f){
    string s;require(bool(f>>s),"ball file");
    replace(s.begin(),s.end(),'_',' ');
    return R(s);
}
struct Patch {
    int a,b;
    Z x0,h;
    P g[6],dv[2];
    bool center()const{return a==0;}
    bool cone()const{return a==4096;}
    Patch(istream& f,int i,int j,int N):a(i),b(j),x0(Z(i)/4096),h(Z(j-i)/4096){
        require(n<N,"increase background order");
        R tail=upper(readball(f));
        for(int k=0;k<6;k++){
            P& y=g[k];
            y.tail=upper(tail/(N+1));
            if(k==2||k==3)dv[k-2].tail=upper(tail/abs(h));
            for(int t=0;t<=N;t++){
                Z u(readball(f));
                if(t<=n)y.set(t,u);
                else y.tail=upper(y.tail+abs(u));
                if((k==2||k==3)&&t){
                    P& d=dv[k-2];
                    if(t<=n+1)d.set(t-1,u*t/h);
                    else d.tail=upper(d.tail+abs(u*t/h));
                }
            }
        }
    }
};
using PM=vector<vector<P>>;
enum {H,U,B,F,p,q,Q,W,C,N};
// t d/dt in the physical T frame, ordered H,U,B,F,p,q,Q,W,C,N.
PM matrix(const Patch& e,Z s){
    P t;t.set(1,1);
    P x=e.x0+e.h*t,A=e.g[0],b=e.cone()?1+e.h*t*e.g[1]:e.g[1];
    P r=x*b.inv(),k=1+r,y=2*x*(b+x).inv();
    P a=x*e.g[2],c=x*e.g[3],w{Z(omega)};
    P da=k*(a+x*x*e.dv[0])+w*r*c,dc=k*(c+x*x*e.dv[1])-w*r*a;
    P base=e.center()?k.inv():e.h*x.inv()*k.inv();
    P reg=e.center()?base:t*base;
    P sing=e.cone()?base*(b+x)*(e.h*(e.g[1]-1)).inv():reg*(b+x)*(b-x).inv();
    int L=ell*(ell+1);
    PM M(m,vector<P>(m));
    M[H][Q]=2*a; M[H][W]=2*c;
    M[U][H]=2; M[U][U]=-2;
    M[U][Q]=0-2*a; M[U][W]=0-2*c;
    M[U][p]=0-4*a; M[U][q]=0-4*c;
    M[B][B]=1-a*a-c*c; M[B][U]=1;
    M[F][H]=A*(1+L/2); M[F][F]=0-A;
    M[F][U]=A*(L/2); M[F][B]=A*(2*L);
    if(ell>1){
        M[U][N]=-(L-2)/2;
        M[F][C]=A*(L*(L-2)/4);
        M[C][N]=1;
        M[N][H]=M[N][U]=0-2*A; M[N][B]=0-4*A;
        M[N][N]=y*(s+1)-A; M[N][C]=y*s;
    }
    M[p][Q]=M[q][W]=1;
    for(int i=0;i<2;i++){
        P v=i?c:a,d=i?dc:da;
        auto& row=M[Q+i];
        row[B]=L*A*v;row[F]=0-d-A*v;
        for(int j:{H,U,B,F,C})if(j<m)row[j]=row[j]-v*M[F][j];
        row[p+i]=L*A+y*s;row[Q+i]=y*(s+1)-A;
        row[p+1-i]=row[Q+1-i]=y*w*(1-2*i);
    }
    for(int i=0;i<m;i++){
        for(auto& u:M[i])if(acb_poly_length(u.p.v)||!arb_is_zero(u.tail.v))
            u=u*((i==Q||i==W||i==N)?sing:reg);
        M[i][i]=M[i][i]-reg*r*s;
        if(e.center())M[i][i]=M[i][i]-ell;
    }
    for(int i:{p,Q}){
        M[i][i+1]=M[i][i+1]-reg*r*w;
        M[i+1][i]=M[i+1][i]+reg*r*w;
    }
    return M;
}
Mat zeros(int r,int c){return Mat(r,V(c));}
Mat solve(const Mat& a,const Mat& b){
    int d=a.size(),j=b[0].size();
    AcbMat A(d,d),B0(d,j),X(d,j);
    for(int i=0;i<d;i++){
        for(int l=0;l<d;l++)A.set(i,l,a[i][l]);
        for(int l=0;l<j;l++)B0.set(i,l,b[i][l]);
    }
    require(acb_mat_solve(X.v,A.v,B0.v,precision),"pivot");
    Mat result=zeros(d,j);
    for(int i=0;i<d;i++)for(int l=0;l<j;l++)result[i][l]=X(i,l);
    return result;
}
Mat initial(const PM& M,bool center){
    Mat y=zeros(m,center?nc:m-nc);
    if(center){
        y[p][0]=y[q][1]=1;y[Q][0]=y[W][1]=ell;
        if(ell>1){
            y[C][2]=1;y[N][2]=ell;
            y[U][2]=-ell*(ell-1)/2;y[B][2]=Z(-ell)/2;
            y[F][2]=-ell*(ell+1)/2;
        }
    }else{
        Mat a=zeros(m,m);
        int k=0;
        for(int i=0;i<m;i++){
            if(i==Q||i==W||i==N)
                for(int j=0;j<m;j++)a[i][j]=M[i][j].at(0);
            else {a[i][i]=1;y[i][k++]=1;}
        }
        y=solve(a,y);
    }
    for(int i=0;i<m;i++)for(int l=0;l<int(y[0].size());l++){
        Z d;
        for(int j=0;j<m;j++)d=d+M[i][j].at(0)*y[j][l];
        require(d.contains_zero(),"indicial residual");
    }
    return y;
}
struct Sample {int x;Z h;Mat val[3];Z bg[6][3];};
struct Result {Mat end;vector<Sample> samples;};
// Frobenius or ordinary propagation. Matrix rows act on all basis columns.
void advance(Result& out,const Patch&e,Z s){
    PM M=matrix(e,s);
    bool init=e.center()||e.cone();
    Mat y=init?initial(M,e.center()):out.end;
    int d=y[0].size();
    vector<AcbPoly> z(m*d);
    vector<pair<int,int>> active;
    for(int i=0;i<m;i++){
        for(int j=0;j<m;j++)if(acb_poly_length(M[i][j].p.v)>1)active.emplace_back(i,j);
        for(int l=0;l<d;l++)acb_poly_fit_length(z[i*d+l].v,n+1);
    }
    Mat a=zeros(m,m);
    vector<R> yn(n+1),an(n+2);
    out.end=zeros(m,d);
    Sample sample{};sample.x=e.a;sample.h=e.h;
    for(int j=0;j<6;j++)for(int k=0;k<3;k++)sample.bg[j][k]=e.g[j].at(k);
    if(e.cone()){sample.bg[1][2]=e.h*sample.bg[1][1];sample.bg[1][1]=e.h*sample.bg[1][0];sample.bg[1][0]=1;}
    for(int k=0;k<=n;k++){
        if(k){
            y=zeros(m,d);
            for(auto [i,j]:active){
                auto u=M[i][j].p.v;
                for(int l=0;l<d;l++){
                    auto v=y[i][l].v;
                    acb_dot(v,v,0,u->coeffs+1,1,z[j*d+l].v->coeffs+k-1,-1,min<long>(k,u->length-1),precision);
                }
            }
            if(init){
                for(int i=0;i<m;i++)for(int j=0;j<m;j++)a[i][j]=Z(i==j?k:0)-M[i][j].at(0);
                y=solve(a,y);
            }else for(auto& row:y)for(auto& u:row)u=u/k;
        }
        if(k<3)sample.val[k]=y;
        for(int i=0;i<m;i++){
            R sum;
            for(int j=0;j<m;j++)sum=sum+abs(M[i][j].at(k));
            an[k]=maximum(an[k],sum);
            for(int l=0;l<d;l++){
                Z v=y[i][l];yn[k]=maximum(yn[k],abs(v));
                acb_set(z[i*d+l].v->coeffs+k,v.v);
                out.end[i][l]=out.end[i][l]+v;
            }
        }
    }
    for(int i=0;i<m;i++){
        R sum;for(auto& u:M[i])sum=sum+u.tail;
        an[n+1]=maximum(an[n+1],sum);
    }
    for(int k=n;k>=0;k--)an[k]=upper(an[k]+an[k+1]);
    R defect;
    for(int k=0;k<=n;k++)defect=defect+yn[k]*an[n+1-k];
    if(!(an[0]<n+1))throw domain_error("contraction "+to_string(e.a)+" "+an[0].str());
    R rad=upper(defect/(n+1-an[0]));
    for(auto& row:out.end)for(auto& v:row)v=inflate(v,rad);
    if(!e.center())out.samples.push_back(sample);
}
Result path(int side,Z s){
    ifstream f(".build/bg"+to_string(side));
    Result out;
    int a,b,N0,last=side?4096:0;
    while(f>>a>>b>>N0){
        require(last==a,"mesh");
        advance(out,Patch(f,a,b,N0),s);last=b;
    }
    require(last==(side==2?6300:1024),"endpoint");
    return out;
}
struct Match {Mat a;Z det;vector<Sample> data[3];};
Match match(Z s,bool exterior=false){
    Match out;out.a=zeros(m,m);
    AcbMat T(m,m);
    for(int i=0;i<(exterior?3:2);i++){
        auto r=path(i,s);out.data[i]=std::move(r.samples);
        if(i<2)for(int j=0;j<m;j++)for(int k=0;k<int(r.end[j].size());k++){
            int l=i?k+nc:k;
            out.a[j][l]=i?-r.end[j][k]:r.end[j][k];T.set(j,l,out.a[j][l]);
        }
    }
    acb_mat_det(out.det.v,T.v,precision);
    return out;
}

Z det(const Mat& a){
    AcbMat b(m,m);
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)b.set(i,j,a[i][j]);
    Z z;acb_mat_det(z.v,b.v,precision);return z;
}
R big("1e-20"),step("1e-42"),small("1e-54");
// Holomorphic parameter bounds from symmetric differences and Cauchy.
Mat enclosure(const Mat&a,const Mat&b,const Mat&c,const Mat&box,Mat* derivative=nullptr){
    Mat y=a;
    for(int i=0;i<int(y.size());i++)for(int j=0;j<int(y[i].size());j++){
        R M=upper(abs(box[i][j]-a[i][j]));
        Z slope=inflate((b[i][j]-c[i][j])/(2*step),upper(2*M*step*step/(big*big*big)));
        y[i][j]=inflate(a[i][j],upper(small*(abs(slope)+2*M*small/(big*big))));
        if(derivative){
            R second=upper(abs(b[i][j]+c[i][j]-2*a[i][j])/(step*step)+4*M*step*step/power(big,4));
            (*derivative)[i][j]=inflate(slope,upper(second*small+8*M*small*small/power(big,3)));
        }
    }
    return y;
}
void emit(ostream& os,Z z){
    for(auto u:{z.re(),z.im()}){
        auto t=u.str(65);
        replace(t.begin(),t.end(),' ','_');os<<" "<<t;
    }
}
void export_mode(vector<Match>& v,Mat& a,Z s){
    Mat co;
    for(int omit=0;omit<m;omit++){
        Mat lhs,rhs;
        for(int i=0;i<m;i++)if(i!=omit){
            lhs.emplace_back(a[i].begin()+1,a[i].end());rhs.push_back({-a[i][0]});
        }
        try{co=solve(lhs,rhs);break;}catch(const domain_error&){}
    }
    require(!co.empty(),"null vector normalization");
    V coeff{1};
    for(auto row:co)coeff.push_back(row[0]);
    for(auto row:a){
        Z z;for(int j=0;j<m;j++)z=z+row[j]*coeff[j];
        require(z.contains_zero(),"match residual");
    }
    cout<<"normalized p lead=1, second="<<coeff[1].canonical(20)<<endl;
    ofstream os(".build/jet"+to_string(ell));
    emit(os,inflate(s,small));os<<"\n";
    for(int i=0;i<3;i++)for(size_t j=0;j<v[0].data[i].size();j++){
        auto get=[&](int t)->const Sample&{return v[t].data[i][j];};
        auto& e=get(0);
        os<<e.x;emit(os,e.h);
        for(auto& row:e.bg)for(auto z:row)emit(os,z);
        for(int k=0;k<3;k++){
            Mat y=enclosure(e.val[k],get(1).val[k],get(2).val[k],get(3).val[k]);
            for(auto& row:y){
                Z z;
                for(int l=0;l<int(row.size());l++)z=z+row[l]*coeff[l+(i?nc:0)];
                emit(os,z);
            }
        }
        os<<"\n";
    }
    require(bool(os),"jet output");
}
int main(int argc,char**argv)try{
    Precision bits(352);
    require(argc==2,"degree");
    ell=stoi(argv[1]);require(ell>=1&&ell<=3,"degree range");
    if(ell==1){m=8;nc=2;}
    n=166;
    if(ell==1)small=R("1e-49");
    if(ell==3)step=R("1e-40");
    ifstream bg("background_root.txt"),seed(ell==2?"growth.seed":ell==1?"dipole.seed":"octupole.seed");
    omega=inflate(readball(bg),R("1.01e-93"));
    R re=readball(seed),im=readball(seed);
    Z s=mid(Z(re,im));
    vector<Z> param{s,s+step,s-step,inflate(s,big)};
    auto v=parallel_for_deterministic(4,4,[&](size_t k){auto result=match(param[k],ell==2);flint_cleanup();return result;});
    Mat der=zeros(m,m);
    Mat a=enclosure(v[0].a,v[1].a,v[2].a,v[3].a,&der);
    Z d;
    for(int i=0;i<m;i++){Mat t=a;t[i]=der[i];d=d+det(t);}


    require(abs(v[0].det)/small+radius(d)<abs(mid(d)),"Rouche");
    cout<<"ell="<<ell<<" simple root "<<inflate(s,small).canonical(49)<<" about seed midpoint"<<endl;
    const string fd[]={"","1e-48","2e-46","12e-42"};
    const string dd[]={"","350","2e11","12e12"};
    const string dr[]={"","1e-9","0.01","3e10"};
    require(abs(v[0].det)<R(fd[ell]) && abs(mid(d))>R(dd[ell]) && radius(d)<R(dr[ell]),"display bounds");
    cout<<"|det| < "<<fd[ell]<<"  |mid derivative| > "<<dd[ell]<<"  derivative error < "<<dr[ell]<<endl;
    export_mode(v,a,s);
    return 0;
}catch(const exception& e){cerr<<e.what()<<endl;return 1;}
