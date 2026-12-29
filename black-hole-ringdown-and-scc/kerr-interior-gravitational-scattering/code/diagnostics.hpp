// Independent four-dimensional finite differences of the coordinate metric.
// No evolved Ricci source or field-equation substitution is used here.
namespace audit {
using Row=array<double,4>;
using Mat=array<Row,4>;
using T3=array<Mat,4>;
using T4=array<T3,4>;
using Six=array<array<double,6>,6>;
const int P[6]={0,0,0,1,1,2},Q[6]={1,2,3,2,3,3};
Mat metric(V x){
    auto [a,c,d,F,b,e]=x;
    double m=a*b+c*e,l=c*b+d*e;
    return Mat{Row{m*b+l*e,-F,m,l},Row{-F,0,0,0},Row{m,0,a,c},Row{l,0,c,d}};
}
Mat inv(V x){
    auto [a,c,d,F,b,e]=x;
    double w=a*d-c*c;
    return Mat{Row{0,-1/F,0,0},Row{-1/F,0,b/F,e/F},Row{0,b/F,d/w,-c/w},Row{0,e/F,-c/w,a/w}};
}
Mat frame(V x){
    auto [a,c,d,F,b,e]=x;
    double k=1/sqrt(2*F),y=sqrt(d/det(x));
    return Mat{Row{k,k,-b*k,-e*k},Row{k,-k,-b*k,-e*k},Row{0,0,y,-y*c/d},Row{0,0,0,1/sqrt(d)}};
}
struct Meas { double H,M,LL,NN,ric,K,prod,dS; };
Meas measure(const Grid& grid,int u,int v,int i){
    auto at=[&](int p,int q,int r){
        int l=i+r;
        bool flip=l<0||l>=n;
        if(flip)l=l<0?-1-l:2*n-1-l;
        V x=grid[ix((u+p)*(nv+1)+v+q,l)];
        if(flip){x[1]*=-1;x[4]*=-1;}
        return metric(x);
    };
    V x=grid[ix(u*(nv+1)+v,i)];
    Mat ig=inv(x),e=frame(x);
    T3 d{},Gamma{},U{};T4 dd{};
    double h[]={du,dv,dt};
    const double b1[]={1,-8,0,8,-1},b2[]={-1,16,-30,16,-1};
    for(int p=0;p<3;p++)for(int l=-2;l<=2;l++){
        int dx[3]={};dx[p]=l;
        Mat m=at(dx[0],dx[1],dx[2]);
        for(int a=0;a<4;a++)for(int b=0;b<4;b++){
            d[p][a][b]+=b1[l+2]*m[a][b]/(12*h[p]);
            dd[p][p][a][b]+=b2[l+2]*m[a][b]/(12*sq(h[p]));
        }
        for(int q=p+1;q<3;q++)for(int k=-2;k<=2;k++){
            dx[q]=k;
            Mat f=at(dx[0],dx[1],dx[2]);
            dx[q]=0;
            for(int a=0;a<4;a++)for(int b=0;b<4;b++)
                dd[p][q][a][b]=dd[q][p][a][b]+=b1[l+2]*b1[k+2]*f[a][b]/(144*h[p]*h[q]);
        }
    }
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){
        Gamma[a][b][c]=(d[b][a][c]+d[c][a][b]-d[a][b][c])/2;
        for(int l=0;l<4;l++)U[l][b][c]+=ig[l][a]*Gamma[a][b][c];
    }
    Six R{},tr{},ortho{};Mat Ric{},r{};
    for(int j=0;j<6;j++)for(int k=0;k<6;k++){
        int a=P[j],b=Q[j],c=P[k],l=Q[k];
        double w=(dd[b][c][a][l]+dd[a][l][b][c]-dd[b][l][a][c]-dd[a][c][b][l])/2;
        for(int m=0;m<4;m++)w+=Gamma[m][a][l]*U[m][b][c]-Gamma[m][a][c]*U[m][b][l];
        R[j][k]=w;
        Ric[b][l]+=ig[a][c]*w;Ric[b][c]-=ig[a][l]*w;
        Ric[a][l]-=ig[b][c]*w;Ric[a][c]+=ig[b][l]*w;
        tr[j][k]=e[a][c]*e[b][l]-e[a][l]*e[b][c];
    }
    double K=0,ric=0;
    for(int j=0;j<6;j++)for(int k=0;k<6;k++){
        for(int a=0;a<6;a++)for(int b=0;b<6;b++)
            ortho[j][k]+=tr[j][a]*tr[k][b]*R[a][b];
        K+=4*((j<3)==(k<3)?1:-1)*sq(ortho[j][k]);
    }
    for(int j=0;j<4;j++)for(int k=0;k<4;k++){
        for(int a=0;a<4;a++)for(int b=0;b<4;b++)r[j][k]+=e[j][a]*e[k][b]*Ric[a][b];
        ric+=sq(r[j][k]);
    }
    double H=r[0][0]+r[1][1]+r[2][2]+r[3][3];
    double M=sqrt(sq(r[0][1])+sq(r[0][2])+sq(r[0][3]));
    double ll=(r[0][0]+r[1][1]-2*r[0][1])/2,nn=ll+2*r[0][1];
    // Mean curvatures along the two null normals via normal projection of Gamma.
    Row vec{};
    for(int m=0;m<4;m++)for(int a=2;a<4;a++)for(int b=2;b<4;b++)vec[m]+=ig[a][b]*U[m][a][b];
    // Orthogonal projection kills angular components. In the normal
    // plane the metric is -2 F du dv.
    double dS=0;
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)dS+=ig[a][b]*d[a][3][3]*d[b][3][3];
    return {H,M,ll,nn,sqrt(ric),K,x[3]*vec[0]*vec[1],dS};
}
double exact(V g){
    double r=g[0],z=sq(a*cos(g[1])),b=r*r;
    return 48*(b*b*b-15*b*b*z+15*b*z*z-z*z*z)/pow(b+z,6);
}
}
void diagnostics(const Grid& g){
    using namespace audit;
    auto row=[&](const char* label){cout<<label<<","<<spin<<","<<amp<<","<<n;};
    array<double,5> norm{},peak{};
    double kerr_err=0,minArea=1e10,minF=1e10;int total=0;
    for(int p=1;p<8;p++)for(int q=1;q<8;q++){
        int u=nu*p/8,v=nv*q/8;
        double area=0,flux=0;
        vector<double> Ks,rs;
        for(int i=0;i<n;i++){
            Meas m=measure(g,u,v,i);
            double res[]={m.H,m.M,m.LL,m.NN,m.ric};
            for(int l=0;l<5;l++){
                if(!isfinite(res[l]))throw runtime_error("constraint");
                norm[l]+=sq(res[l]);peak[l]=max(peak[l],abs(res[l]));
            }
            total++;
            V x=g[ix(u*(nv+1)+v,i)];
            double w=sqrt(det(x)),R=sqrt(w/sin(angle(i)));
            minArea=min(minArea,R);minF=min(minF,x[3]);
            area+=w;flux+=m.prod*w;
            Ks.push_back(m.K);rs.push_back(R);
            if(!isfinite(m.K+R+flux))throw runtime_error("curvature");
            // Along v=0 a separate one-sided extrapolation is supplied below.
        }
        if(p==2 || p==4 || p==7){
            double radius=sqrt(dt*area/2),mass=radius*(1+dt*flux/4)/2;
            auto at=[&](const vector<double>& f,int m){
                int i=n*m/8;
                if(!m)return (9*f[0]-f[1])/8;
                return (9*(f[i-1]+f[i])-f[i-2]-f[i+1])/16;
            };
            row("CUT");cout<<","<<p<<","<<q<<","<<radius<<","<<mass;
            for(int j:{0,1,2,3,4})cout<<","<<at(rs,j)<<","<<at(Ks,j);
            cout<<"\n";
        }
    }
    if(!amp){
        // Polynomial extrapolation of K(v) from v=2h,...,6h.
        for(int p:{2,4,7})for(int i=0;i<n;i++){
            int u=nu*p/8;
            double K=0;
            int w[]={15,-40,45,-24,5};
            for(int j=0;j<5;j++)K+=w[j]*measure(g,u,2+j,i).K;
            double target=exact(geos[ix(2+2*u,i)]);
            kerr_err=max(kerr_err,abs(K-target));
        }
    }
    // Rank test for an additional symmetry commuting with axial rotation.
    // S=norm^2(axial), K and grad(S)^2 are constant along any such orbit.
    auto invariants=[&](int u,int v,int i){
        Meas m=measure(g,u,v,i);
        return V{g[ix(u*(nv+1)+v,i)][2],m.K,m.dS};
    };
    auto rank=[&](int i){
        V D[3];
        for(int k=0;k<3;k++){
            auto val=[&](int j){return invariants(nu/2+(k==0?j:0),nv*3/8+(k==1?j:0),i+(k==2?j:0));};
            D[k]=(1/(12*(k==0?du:k==1?dv:dt)))*(val(-2)-8*val(-1)+8*val(1)-val(2));
        }
        auto [x,y,z]=D;
        return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0]);
    };
    int j=n/4;
    double jac=(9*(rank(j-1)+rank(j))-rank(j-2)-rank(j+1))/16;
    row("ERR");
    for(double v:norm)cout<<","<<sqrt(v/total);
    for(double v:peak)cout<<","<<v;
    cout<<","<<minArea<<","<<minF<<","<<kerr_err<<","<<jac<<"\n";
}
