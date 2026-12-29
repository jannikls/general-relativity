// Independent numeric check, GMP floats (no enclosure claims). No certificate input.
// Taylor algebra: lazy coefficient evaluation and explicit indicial solves.
#include <gmpxx.h>
#include <vector>
#include <array>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <algorithm>
using namespace std;
using R=mpf_class;
using Vec=vector<R>;
using Mat=vector<Vec>;
int N;
R q,g;
struct Node {
    char op;
    int a,b;
    Vec series;
    Node(char k,int l,int r):op(k),a(l),b(r),series(N+1){}
};
vector<Node> graph;
struct J {
    int index;
    J(char k,int l=-1,int r=-1):index(graph.size()){graph.emplace_back(k,l,r);}
    J(const R& c):J('c'){at(0)=c;}
    J(int c):J(R(c)){}
    R& at(int n)const{return graph[index].series[n];}
    bool con()const{return graph[index].op=='c';}
    R eval(R x)const{R v=0; for(int j=N;j>=0;--j)v=v*x+at(j);return v;}
};
J operator+(J a,J b){return J('+',a.index,b.index);}
J operator-(J a,J b){return J('-',a.index,b.index);}
J operator-(J a){return 0-a;}
J operator*(J a,J b){return a.con()?J('k',a.index,b.index):b.con()?J('k',b.index,a.index):J('*',a.index,b.index);}
J operator/(J a,J b){return J('/',a.index,b.index);}
J inv(J a){return 1/a;}
void calc(int j,int start=0){
    R tmp;
    for(int i=start;i<(int)graph.size();i++){
        auto &m=graph[i];
        if(m.a<0)continue;
        R &v=m.series[j];
        Vec &a=graph[m.a].series,&b=graph[m.b].series;
        switch(m.op){
            case '+':v=a[j]+b[j];break;
            case '-':v=a[j]-b[j];break;
            case 'k':v=a[0]*b[j];break;
            case '*':v=0;for(int k=0;k<=j;k++){tmp=a[k]*b[j-k];v+=tmp;}break;
            case '/':v=a[j];for(int k=1;k<=j;k++){tmp=b[k]*m.series[j-k];v-=tmp;}v/=b[0];break;
        }
    }
}
R frac(int a,int b){return R(a)/b;}
struct Point {R a,n;};
Point operator-(Point l,Point r){return {l.a-r.a,l.n-r.n};}
R sizep(Point p){return abs(p.a)+abs(p.n);}
R slope(R a,int sign=1){
    R b=3-q+(5*q+1)*a,A=(1-q*q),C=2+(1+3*q)*a;
    return (b+sign*sqrt(b*b-4*A*C))/(2*A);
}
struct Patch{
    R base,end;
    Point data;
    bool centre()const{return base==0;}
    bool sound()const{return base==1;}
    bool cone()const{return q>0 && abs(base*q-1)<R("1e-70");}
    R xend()const{if(centre())return end/(1+end);return (end-base)/(end+base);}
};
// Use D log h from energy conservation. Differentiate T=g h/(1-a)
// without expanding the numerator into a polynomial in a and n.
struct Fields{J x,z,a,n,Da,h,Ns,F,H,m,L,rho;};
Fields generate(Patch p){
    graph.clear();
    J x('i'),a('i'),n('i'),k(q),G(g);
    x.at(1)=1;a.at(0)=p.data.a;n.at(0)=p.data.n;
    J z=p.centre()?x/(1-x):J(p.base)*(1+x)/(1-x);
    J Ns=z*n,F=(1+k*a)/G,H=(1+k*a)/(1-a),m=Ns-2*F,L=1-a+m-k*Ns;
    J T=2*F+(1-z)*n, h=(1-a)*T/G;
    J Da=m-a*L-k*a*a*Ns;
    J numer=T*(2-(G+2*k*a)*Ns-2*L+Da/(1-a))-2*k*Da/G+2*L*Ns;
    J rho=p.centre()?inv(2*L*(1-x)):x/(L*(1-x*x)); // x d/dx = rho D
    J fa=rho*Da,fn=p.sound()?-numer/(2*L*(1+x)):rho*numer/(1-z);
    calc(0);
    if((p.centre()||p.sound()) && abs(fa.at(0))+abs(fn.at(0))>R("1e-66")) throw runtime_error("compatibility");
    R aa=0,na=0,nn=0;
    if(p.centre()||p.sound()){ // probe the two Jacobian columns in degree one
        calc(1); R da=fa.at(1),dn=fn.at(1);
        a.at(1)=1;calc(1);aa=fa.at(1)-da;na=fn.at(1)-dn;
        a.at(1)=0;n.at(1)=1;calc(1);nn=fn.at(1)-dn;
        if(abs(fa.at(1)-da)>R("1e-65"))throw runtime_error("triangular");
        n.at(1)=0;
    }
    for(int j=1;j<=N;j++){
        calc(j);
        a.at(j)=fa.at(j)/(j-aa);
        n.at(j)=(fn.at(j)+na*a.at(j))/(j-nn);
        calc(j);
    }
    return {x,z,a,n,Da,h,Ns,F,H,m,L,rho};
}
Point go(Patch p){
    auto f=generate(p);R x=p.xend();
    return {f.a.eval(x),f.n.eval(x)};
}
R a0(){return -2/(1+3*q);}
Point start(R a){return {a,slope(a)};}
R cut(){return frac(1,2);}
R mid(){return frac(1,4);}
Point left(R n){
    Point v=go({0,mid(),{a0(),n}});
    return go({mid(),cut(),v});
}
Point right(R a){return go({1,cut(),start(a)});}
Point solve_bg(){
    int save=N;
    R n=R("3.0")-68*q,a=-R("1.34")-4*q;
    for(int j=0;j<12;j++){
        N=min(save,48+j*j*8);
        Point l=left(n),r=right(a),e=l-r;
        if(N==save && sizep(e)<R("1e-66")) break;
        // locally linearize with a small independent perturbation of each datum
        R eps("1e-35");
        Point u=left(n+eps)-l,v=r-right(a+eps);
        R det=u.a*v.n-u.n*v.a;
        n-=eps*(e.a*v.n-e.n*v.a)/det;
        a-=eps*(u.a*e.n-u.n*e.a)/det;
        if(j==11) throw runtime_error("Newton");
    }
    N=save;return {n,a};
}
// Move through infinite y with V as independent variable.
// dw/dV=-L/(M-q V^2 N), dd/dV follows directly from Dlog(d).
struct Fold {R w,V,d,der,curv;};
Fold minimum(R as){
    Point t=go({1,2,start(as)});
    t=go({2,4,t});
    R u=2*t.a,w0=frac(1,2),d0=4*(1-t.a)*(2*(1+q*t.a)/g-3*t.n)/g;
    int save=N;N=max(50,N*2/5);
    while(true){
        graph.clear();
        J V('i'),d('i'),w('i'),k(q),G(g);
        V.at(0)=u;V.at(1)=1;w.at(0)=w0;d.at(0)=d0;
        J a=w*V,F=(1+k*a)/G,M=(2*F-G*d/(1-a))/(1-w*w),Ns=2*F+w*w*M;
        J dv=M-k*V*V*Ns;
        J dw=(a-1-w*w*M+k*Ns)/dv;
        J dd=-d*(2*k*V*(1+2*F)+(G+2*k*a)*w*M)/dv;
        for(int i=0;i<N;i++){calc(i);w.at(i+1)=dw.at(i)/(i+1);d.at(i+1)=dd.at(i)/(i+1);}
        R step=-frac(1,12);
        if(dw.eval(step)<0){
            R cur=0;
            for(int j=0;j<10;j++){
                cur=0;for(int i=N-1;i>=1;i--)cur=cur*step+i*dw.at(i);
                step-=dw.eval(step)/cur;
            }
            Fold result{w.eval(step),u+step,d.eval(step),dw.eval(step),cur};
            N=save;return result;
        }
        w0=w.eval(step);d0=d.eval(step);u+=step;
        if(u<-10)throw runtime_error("missed minimum");
    }
}
Mat zeros(int r,int c){return Mat(r,Vec(c));}
Vec solve(Mat A,Vec b){
    int n=b.size();
    for(int j=0;j<n;j++){
        int r=j;for(int i=j+1;i<n;i++)if(abs(A[i][j])>abs(A[r][j]))r=i;
        swap(A[r],A[j]);swap(b[r],b[j]);R den=A[j][j];
        if(abs(den)<R("1e-80"))throw runtime_error("pivot");
        for(int i=j+1;i<n;i++){
            R c=A[i][j]/den;
            b[i]-=c*b[j];
            for(int k=j+1;k<n;k++)A[i][k]-=c*A[j][k];
        }
    }
    for(int j=n-1;j>=0;j--){
        for(int i=j+1;i<n;i++)b[j]-=A[j][i]*b[i];
        b[j]/=A[j][j];
    }
    return b;
}
R worst_tail;
bool corrupt=false;
// State K,T,C,Q,P uses fluid TIME derivatives T and Q, not spatial momenta.
// Build the two source terms by projecting onto each input component.
// The correction involving mu' - dot(nu) uses the differentiated Taylor series.
Mat advance(Patch p,R s,Mat input={}){
    auto [x,z,a,n,Da,h,Ns,F,H,m,L,rho]=generate(p);
    int first=graph.size();
    J k(q),G(g),freq(s),b=freq*(1-a),xi=k*z;
    J Z=1+xi*(2*h*H-a*a),nu=k*Ns,w=nu*a-1,v=L+a*(nu-1);
    J np('i');
    for(int j=0;j<N;j++)np.at(j)=(j+1)*Ns.at(j+1);
    J DN=(p.centre()?2*x*(1-x):1-x*x)*L*np;
    J twist=DN-2*k*Da/G+(L+w)*m-k*(DN+a*(nu-1)*Ns);
    J acoustic=p.sound()?-inv(2*L*(1+x)):rho/(1-z);
    J wave=p.cone()?-inv(2*L*(1+x)):rho/(1-xi);
    J ang=6*Z+2*xi*a*(2*m+a)-2*xi*h;
    J u=freq*(L-1);
    J scale=2*k*Ns*n; // 2 nu^2 / xi
    vector<vector<J>> cols;
    for(int l=0;l<5;l++){
        J K(int(l==0)),T(int(l==1)),C(int(l==2)),Q(int(l==3)),P(int(l==4));
        J B=T-b*K,M=Q-b*C,phi=K+xi*C;
        J transport=-2*n*phi-2*m*P-M; // dot psi
        J Rpsi=transport-b*P;
        J Sk=G*xi*z*a*Q+z*(4*a+k*(m+2*a))*T-z*(1-k)*M-(Ns+2)*B
            +(ang-2*z*(2*h*H-a*a+k*h))*phi-2*G*z*Z*C
            +2*z*(G*(nu+1)*a-(1-k)*m)*P;
        J Sc=-2*(scale+2*h-6*h*H-2*a*(m-a))*phi+4*Z*C+3*xi*m*Q+4*(m-a)*T
            -(5*nu-2)*M-2*(2*m*nu-2*(m-a)+twist)*P;
        J dT=Sk+z*(b+v)*T+(b-w)*B-freq*Da*K+2*xi*a*Rpsi;
        J dQ=Sc+xi*(b+v)*Q+(b-w)*M-freq*Da*C-2*(m-a)*Rpsi;
        cols.push_back({rho*(B-(u+2*L)*K),acoustic*dT-rho*(u+2*L)*T,
                        rho*(M-(u+4*L)*C),wave*dQ-rho*(u+4*L)*Q,
                        rho*(Rpsi-(u+3*L)*P)});
    }
    for(int j=0;j<N;j++)calc(j,first);
    Mat A=zeros(5,5);
    for(int i=0;i<5;i++)for(int l=0;l<5;l++)A[i][l]=cols[l][i].at(0);
    if(p.centre()){
        R d=s*(1-a0()),lam=-3-d-2*a0();
        input={{1,2+d,0,0,2*p.data.n/lam},{0,0,1,4+d,4/lam}};
    }else if(p.sound()||p.cone()){
        int j=p.sound()?1:3;
        if(p.sound() && !(A[j][j]>1 && A[j][j]<2))throw runtime_error("sonic index");
        if(p.cone() && A[j][j]>=0)throw runtime_error("light index");
        input.clear();
        for(int i=0;i<5;i++)if(i!=j){
            Vec col(5);col[i]=1;col[j]=-A[j][i]/A[j][j];
            input.push_back(col);
        }
    }
    for(auto &init:input){
        Mat y=zeros(5,N);
        for(int i=0;i<5;i++){
            y[i][0]=init[i];
            R r=0;for(int l=0;l<5;l++)r+=A[i][l]*init[l];
            if(abs(r)>R("1e-67"))throw runtime_error("residue");
        }
        R tmp;
        for(int j=1;j<N;j++){
            Mat lhs=zeros(5,5);Vec rhs(5);
            for(int i=0;i<5;i++)for(int l=0;l<5;l++){
                lhs[i][l]=(i==l?j:0)-A[i][l];
                auto &coeff=graph[cols[l][i].index].series;
                for(int r=1;r<=j;r++){tmp=coeff[r]*y[l][j-r];rhs[i]+=tmp;}
            }
            Vec v=solve(lhs,rhs);
            for(int i=0;i<5;i++)y[i][j]=v[i];
        }
        R x0=p.xend(),power;
        mpf_pow_ui(power.get_mpf_t(),x0.get_mpf_t(),N-1);
        for(int i=0;i<5;i++){
            R val=0;
            for(int j=N-1;j>=0;j--)val=val*x0+y[i][j];
            init[i]=val;
            R e=abs(power*y[i].back())/(1+abs(val));
            if(e>worst_tail)worst_tail=e;
        }
    }
    return input;
}
Vec expand(const Mat& basis,const Vec& v){
    Mat A=zeros(5,5);for(int i=0;i<5;i++)for(int j=0;j<5;j++)A[i][j]=basis[j][i];
    return solve(A,v);
}
Vec mix(const Mat& basis,Vec x){
    Vec y(5);for(int j=0;j<4;j++)for(int i=0;i<5;i++)y[i]+=basis[j][i]*x[j];
    return y;
}
R residual(Point p,R s){
    Point ctr{a0(),p.a},son=start(p.n);
    Mat U=advance({0,mid(),ctr},s);
    U=advance({mid(),cut(),go({0,mid(),ctr})},s,U);
    Mat inward=advance({1,cut(),son},s);
    inward.push_back(U[1]);
    Vec coeff=expand(inward,U[0]);
    Mat out=advance({1,2,son},s);
    Vec y=mix(out,coeff);
    if(corrupt)y[3]+=R(".0001"); // spoil sonic transmission
    R z=2,last;
    if(q>0)last=frac(3,5)/q;else last=R("1e14");
    Point data=go({1,2,son});
    while(z<last){
        R end=2*z;
        if(end>last)end=last;
        Patch patch{z,end,data};
        y=advance(patch,s,{y})[0];
        data=go(patch);z=end;
    }
    if(q==0)return y[3]+(1-s*(1-data.a))*y[2]; // J at a large radius
    R edge=1/q;
    Point bg=go({last,edge,data});
    Mat plane=advance({edge,last,bg},s);
    plane.push_back({0,0,0,1,0});
    return expand(plane,y)[4];
}
R eigen(Point p,int iterations){
    R x=R(".35215633")+q*(R("5.915")-43*q),y=x+frac(1,100000);
    R a=residual(p,x),b=residual(p,y);
    for(int j=0;j<iterations;j++){
        if(b==0 || abs(y-x)<R("1e-82"))break;
        R z=y-b*(y-x)/(b-a);
        x=y;y=z;a=b;b=residual(p,y);
    }
    cout<<" s "<<y<<" f "<<b<<" last "<<worst_tail;
    return y;
}
int main(int argc,char**argv){
    if(argc<4)throw runtime_error("q order task [iterations]");
    mpf_set_default_prec(384);q.set_prec(384);g.set_prec(384);worst_tail.set_prec(384);
    N=stoi(argv[2]);q=R(argv[1]);g=1+q;
    Point p=solve_bg();R a=p.n,n=slope(a),L=1-a+n-2*(1+q*a)/g-q*n;
    cout<<setprecision(79)<<"q "<<q<<" N "<<N<<" n "<<p.a<<" a "<<a<<" ratio "<<(1-a)/L;
    string task=argv[3];
    if(task=="min"||task=="both"){
        Fold f=minimum(a);
        cout<<" V "<<f.V<<" G "<<f.w+sqrt(q)<<" curvature "<<f.curv<<" d "<<f.d;
    }
    if(task!="min"){
        R s=eigen(p,argc>4?stoi(argv[4]):5);
        if(task=="check"){
            R step("1e-8"),off=residual(p,s+step),back=residual(p,s-step);
            corrupt=true;
            R bad=residual(p,s);
            cout<<" below "<<back<<" above "<<off<<" jump "<<bad;
        }
    }
    cout<<endl;
}
