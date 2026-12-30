#include "points.hpp"
// Monomials in one or two unit parameters, ordered by total degree.
struct Basis{
    int m,n;
    vector<vector<pair<int,int>>> pairs;
    vector<pair<int,int>> tail;
    int index(int i,int j)const{return n==m+1?i:(i+j)*(i+j+1)/2+j;}
    Basis(int degree,int dim):m(degree),n(dim==1?m+1:(m+1)*(m+2)/2),pairs(n){
        vector<pair<int,int>> powers(n);
        for(int i=0;i<=m;i++)for(int j=0;j<=(dim==1?0:m-i);j++)
            powers[index(i,j)]={i,j};
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int u=powers[i].first+powers[j].first,v=powers[i].second+powers[j].second;
            if(u+v<=m)pairs[index(u,v)].push_back({i,j});else tail.push_back({i,j});
        }
    }
};
struct Model{
    B r;vector<Y> u;Y e;
    Model(int n):u(n){}
    Y hull(){
        Y y=u[0];
        for(int j=0;j<3;j++){
            B w=e[j];for(size_t i=1;i<u.size();i++)w=w+absval(u[i][j]);
            y[j]=err(y[j],upper(w));
        }
        return y;
    }
};
using Tensor=vector<Poly>;
Poly sub(Poly x,const Poly& y){inc(x,y,-1);return x;}
Poly sum(Poly x,const Poly& y){inc(x,y);return x;}
Poly deriv(const Poly& x,bool singular){
    auto y=der(x);if(singular)y.insert(y.begin(),B(0));return y;
}
B coeff(const Poly& v,int j){return j<int(v.size())?v[j]:B(0);}
B tailBound(Basis& b,Poly& x,Poly& y){
    B z;for(auto [i,j]:b.tail)addmul(z,x[i],y[j]);return upper(z);
}
// Polynomial in the parameters, with full polynomial defects in local time.
// Solve a scalar linearized recurrence at each successive monomial.
struct Sweep{
    Coeff c;
    vector<Triple> u;
    Tensor T,S,L,A,W;
    Poly M,Eh,Ep,Eq;
    Y loss,box;
    B dx;
    Sweep(Basis& b,Model& t,B d,int n,int chart):c(t.r,d,chart),u(b.n),
        T(b.n),S(b.n),L(b.n),A(b.n),W(b.n),dx(chart?B(1):d){
        Poly tN(b.n),sN(tN),lN(tN),aN(tN),wN(tN);
        B lam;
        Y y=t.u[0];
        if(chart){
            y[2]=rootQ(y[0],y[1],chart);
            auto f=field(t.r,y,chart);lam=f.Q/f.k;
        }
        u[0]=predict(c,y,d,n,chart,lam);
        for(int i=0;i<b.n;i++){
            Poly Bnl{0},Fnl{0};
            for(auto [j,k]:b.pairs[i])if(j&&k){
                inc(Bnl,mul(L[j],T[k]));
                inc(Fnl,mul(T[j],W[k]));
                inc(Fnl,scale(mul(A[j],S[k]),dx));
            }
            if(i){
                inc(Fnl,scale(mul(Bnl,S[0]),dx));
                for(auto& p:u[i])p.resize(n+1);
                auto& h=u[i][0];auto& p=u[i][1];auto& q=u[i][2];
                h[0]=mid(t.u[i][0]);p[0]=mid(t.u[i][1]);
                if(!chart)q[0]=mid(t.u[i][2]);
                Poly z(n+1);
                for(int j=0;j<=(chart?n:n-1);j++){
                    B res=coeff(Fnl,j)+dot(Eh,h,j)+dot(Ep,p,j)+dot(Eq,q,j)+dot(M,z,j,1);
                    if(chart){
                        q[j]=mid(-res/(j*M[0]+Eq[0]));z[j]=j*q[j];
                    }else{
                        q[j+1]=mid(-res/((j+1)*M[0]));z[j]=(j+1)*q[j+1];
                    }
                    if(j<n){
                        h[j+1]=mid(d*p[j]/(j+1));p[j+1]=mid(d*q[j]/(j+1));
                    }
                }
            }
            Trace tr(c,u[i][0],u[i][1],u[i][2]);
            T[i]=tr.T;S[i]=tr.S;L[i]=tr.L;
            W[i]=sub(mul(c.k,deriv(u[i][2],chart)),scale(tr.V,dx));
            A[i]=sub(mul(L[i],T[0]),tr.U);
            if(i){inc(A[i],mul(L[0],T[i]));inc(A[i],Bnl);}
            if(!i){
                M=mul(T[0],c.k);
                Poly Ah=sum(scale(T[0],4),scale(L[0],3));
                Poly Ap=sub(sum(scale(mul(c.r,T[0]),-2),mul(c.A,L[0])),c.f);
                Eh=sum(scale(W[0],3),scale(sum(mul(Ah,S[0]),scale(A[0],2)),dx));
                Ep=sum(mul(c.A,W[0]),scale(sub(sum(mul(Ap,S[0]),mul(A[0],c.b)),mul(T[0],c.l)),dx));
                Eq=scale(sub(sum(mul(c.g,S[0]),mul(A[0],c.D)),mul(T[0],c.m)),dx);
            }
            Poly res{0};
            for(auto [j,k]:b.pairs[i]){
                inc(res,mul(T[j],W[k]));
                inc(res,scale(mul(A[j],S[k]),dx));
            }
            loss[2]=loss[2]+sumabs(res);
            for(int j=0;j<2;j++)loss[j]=loss[j]+sumabs(sub(der(u[i][j]),scale(u[i][j+1],d)));
            for(int j=0;j<3;j++)if(!i)box[j]=range(u[i][j]);else box[j]=err(box[j],sumabs(u[i][j]));
            tN[i]=sumabs(T[i]);sN[i]=sumabs(S[i]);lN[i]=sumabs(L[i]);
            aN[i]=sumabs(A[i]);wN[i]=sumabs(W[i]);
        }
        loss[2]=upper(loss[2]+tailBound(b,tN,wN)+mag(dx)*(tailBound(b,aN,sN)+tailBound(b,lN,tN)*sumabs(sN)));
        for(int j=0;j<2;j++)loss[j]=upper(loss[j]);
    }
};
void sweep(Basis& b,Model& t,B d,int n,int chart=0,int sign=-1){
    Sweep z(b,t,d,n,chart);
    B r=err(t.r+d/2,d/2);
    Y init=t.e,w,end;
    for(int j=0;j<3;j++){
        for(int i=0;i<b.n;i++)init[j]=init[j]+mag(t.u[i][j]-z.u[i][j][0]);
        init[j]=chart&&j==2?B(0):upper(init[j]);
        w[j]=upper(init[j]*2+two(-40));
    }
    require(chart==0||chart==1,"unsupported chart");
    for(int trial=0;trial<20;trial++){
        Y y;for(int j=0;j<3;j++)y[j]=err(z.box[j],w[j]);
        auto f=field(r,y,chart);
        require(lt(f.T,0)&&(!sign||lt(0,sign*f.S))&&f.k.nz(),"trace tube "+show(r)+" "+show(f.S));
        Y loss=z.loss;loss[2]=mag(loss[2]/(f.k*f.T));
        if(chart){
            B gap=-upper(f.Q/f.k);
            require(gap.pos(),"origin damping");
            end[1]=upper(init[1]+loss[1]+mag(d)*w[2]);
            end[0]=upper(init[0]+loss[0]+mag(d)*w[1]);
            end[2]=upper((loss[2]+mag(f.H/f.k)*w[0]+mag(f.P/f.k)*w[1])/gap);
        }else end=transport(init,loss,d,{d*f.H/f.k,d*f.P/f.k,d*f.Q/f.k});
        bool ok=true;
        for(int j=0;j<3;j++)if(!lt(maxb(init[j],end[j]),w[j])){
            ok=false;w[j]=upper(maxb(init[j],end[j])*B(5)/4+two(-49));
        }
        if(ok){
            t.e=end;
            for(int i=0;i<b.n;i++)for(int j=0;j<3;j++){
                B v=eval(z.u[i][j]);t.u[i][j]=mid(v);t.e[j]=upper(t.e[j]+rad(v));
            }
            t.r=t.r+d;++steps;return;
        }
    }
    throw runtime_error("sweep enclosure "+show(t.r));
}
Basis* basis;
struct TM {
    Poly v;
    B e;
    TM(long n=0):v(basis->n){v[0]=n;}
    TM(B x):v(basis->n){v[0]=x;}
    B norm()const{return sumabs(v);}
    B hull()const{return err(v[0],sumabs(v,1)+e);}
};
TM operator+(TM x,TM y){inc(x.v,y.v);x.e=upper(x.e+y.e);return x;}
TM operator-(TM x){x.v=scale(x.v,-1);return x;}
TM operator-(TM x,TM y){return x+(-y);}
TM operator*(TM x,TM y){
    TM z;
    for(int k=0;k<basis->n;k++)for(auto [i,j]:basis->pairs[k])addmul(z.v[k],x.v[i],y.v[j]);
    B e=x.e*(y.norm()+y.e)+y.e*x.norm();
    for(auto [i,j]:basis->tail)addmul(e,absval(x.v[i]),absval(y.v[j]));
    z.e=upper(e);return z;
}
TM operator/(TM x,TM y){
    TM z;
    for(int k=0;k<basis->n;k++){
        B w=x.v[k];
        for(auto [i,j]:basis->pairs[k])if(j)w=w-z.v[i]*y.v[j];
        z.v[k]=w/y.v[0];
    }
    z.e=mag((x-y*z).hull()/y.hull());
    return z;
}
struct DT{
    TM a,b;
    DT(long n=0):a(n){}
    DT(TM x,TM y=0):a(x),b(y){}
};
DT operator+(DT x,DT y){return {x.a+y.a,x.b+y.b};}
DT operator-(DT x,DT y){return {x.a-y.a,x.b-y.b};}
DT operator-(DT x){return DT(0)-x;}
DT operator*(DT x,DT y){return {x.a*y.a,x.a*y.b+x.b*y.a};}
DT operator/(DT x,DT y){TM q=x.a/y.a;return {q,(x.b-q*y.b)/y.a};}
B subset(TM& v,int i,int j,int N){
    B X=err(B(2*i+1-N)/N,B(1)/N),Y=err(B(2*j+1-N)/N,B(1)/N);
    B a;
    for(int k=basis->m;k>=0;k--){
        B c;
        for(int l=basis->m-k;l>=0;l--)c=c*Y+v.v[basis->index(k,l)];
        a=a*X+c;
    }
    return err(a,v.e);
}
void terminalBox(Model& t,Basis& b){
    basis=&b;
    TM y[3];
    for(int j=0;j<3;j++){
        for(int i=0;i<b.n;i++)y[j].v[i]=t.u[i][j];
        y[j].e=t.e[j];
    }
    B x=a()-t.r;
    auto f=Field<TM>(t.r,y[0],y[1],y[2],2);
    TM z=-f.N/(f.k*TM(x));
    auto g=Field<DT>({TM(t.r),1},{y[0],y[1]},{y[1],y[2]},{y[2],z},2);
    TM w=(z-(g.N/g.k).b)/TM(x);
    B Z=z.hull(),W=w.hull();
    require(x.pos()&&W.pos(),"terminal entry");
    int N=48;
    B r=span(t.r,a()),lo=1000,hi=-1000,llo=2,lhi=1;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){
        Y u;
        for(int k=0;k<3;k++)u[k]=subset(y[k],i,j,N);
        B zz=subset(z,i,j,N),ww=subset(w,i,j,N);
        B radius=upper(3*x*mag(ww));
        for(int it=0;it<10;it++){
            B V=err(zz,radius);
            auto v=u;
            for(int k=2;k>=0;k--)v[k]=u[k]+span(0,x)*(k==2?V:v[k+1]);
            auto E=Field<J>({r,1},{v[0],v[1],v[2]/2},{v[1],v[2],V/2},{v[2],V},2);
            B lam=(E.Q/E.k).a,nu=2-lam;
            require(lt(E.T.a,0)&&lt(E.S.a,0)&&lt(1,lam)&&lt(lam,2),"terminal tube "+show(lam));
            B H=2*(E.N/E.k).c,dlam=(E.Q/E.k).b;
            B need=upper(x*(mag(ww)+mag(H)/nu)/(lam-1));
            if(!lt(need,radius)){
                radius=upper(need*B(11)/10);require(it<9,"trap");continue;
            }
            B e=expb(err(0,x*mag(dlam)));
            B A=expb(nu*logb(x))*(e*ww-e*H/nu);
            lo=-maxb(-lo,-A);hi=maxb(hi,A);llo=-maxb(-llo,-lam);lhi=maxb(lhi,lam);
            require(lt(8,A)&&lt(A,11)&&lt(num("1.55"),lam)&&lt(lam,num("1.59")),"leaf bounds "+show(A));
            break;
        }
    }
    cout<<"box "<<steps<<" "<<N*N<<" x "<<decimal(x,13)<<" A "<<decimal(lo,6)<<" "<<decimal(hi,6)
        <<" lambda "<<decimal(llo,6)<<" "<<decimal(lhi,6)<<endl;
}
void tableBox(int m,int n){
    Basis b(m,2);
    Model t(b.n);
    t.u[0]={sqr(pi())*299/10000,-sqr(pi())*364/10000,0};
    t.u[1][0]=sqr(pi())/20000;t.u[2][1]=sqr(pi())/20000;
    sweep(b,t,two(-10),n,1);
    while(steps<279){
        double r=dbl(t.r);
        double h=min({.10*r,.10*dbl(a()-t.r),r<.7?.005:.014});
        B d;arb_set_d(d.v,h);
        sweep(b,t,d,n);


    }
    terminalBox(t,b);
}
