#include "gm.hpp"
using Point=vector<B>;
using Matrix=vector<Point>;
Matrix inverse(Matrix x){
    int n=x.size();
    Matrix y(n,Point(n));
    for(int j=0;j<n;j++)y[j][j]=1;
    for(int j=0;j<n;j++){
        int k=j;
        for(int i=j+1;i<n;i++)if(abs(dbl(x[i][j]))>abs(dbl(x[k][j])))k=i;
        swap(x[k],x[j]);swap(y[k],y[j]);
        B d=x[j][j];
        for(int i=0;i<n;i++){x[j][i]=x[j][i]/d;y[j][i]=y[j][i]/d;}
        for(int i=0;i<n;i++)if(i!=j){
            B v=x[i][j];
            for(int l=0;l<n;l++){x[i][l]=x[i][l]-v*x[j][l];y[i][l]=y[i][l]-v*y[j][l];}
        }
    }
    for(auto& row:y)for(auto& x:row)x=mid(x);
    return y;
}
B dp(const Point& x,const Point& y){
    B z;
    for(size_t j=0;j<x.size();j++)addmul(z,x[j],y[j]);
    return z;
}
int scaleGerm(B h,B p){
    B lam=field(0,{h,p,0},1).Q*64/9;
    if(lt(lam,-12))return 16;
    if(lt(lam,-5))return 15;
    if(lt(lam,-2))return 18;
    return 22;
}
struct Map{
    int id,dir,c,K;
    B h,p,target,start;
    Map(int i,Point x):id(i){
        c=i==0?1:i==3?3:2;
        h=x[i==0?0:i==3?4:1];p=x[i==0?3:i==3?5:2];
        K=c==1?scaleGerm(h,p):14;
        target=i<2?B(5)/4:B(64)/25;
        dir=i%2==0?1:-1;
        start=c==3?mid(h-two(-25)):B(0);
    }
    Y run(B dh,B dp,int n,bool check,bool certify=false){
        State t;
        if(c==3)t=moving(h+dh,p+dp,start,n);
        else t=germ(h+dh,p+dp,c,dir,n,K);
        Y delta;
        if(certify){
            if(c==3)movableDisk(h,p,two(-21),diskWidth());
            else fixedDisk(h,p,c,two(-K));
            // Cauchy in the complex line from the center to the perturbation.
            delta.fill(21*two(-88)/diskWidth());
        }
        for(int j=0;j<3000;j++){
            double r=dbl(t.r);
            double H=min({.032,.105*r,.105*abs(dbl(a()-t.r))});
            if(id==2)H=min(H,.1*(2.605-r));
            if(c==3)H=min(H,.10*abs(dbl(h-t.r)));
            bool last=H>=abs(dbl(target-t.r));
            B d;arb_set_d(d.v,H*dir);if(last)d=target-t.r;
            if(check){
                B y=err(t.r+d/2,d/2);
                Y box=pointStep(t,d,n);
                if(certify){
                    Y w,end;
                    for(int i=0;i<3;i++)w[i]=upper(delta[i]*2);
                    for(int k=0;k<12;k++){
                        Field<Z> e(Z(y),Z(box[0])+disk(w[0]),Z(box[1])+disk(w[1]),Z(box[2])+disk(w[2]));
                        Z b=Z(d)/e.k;
                        end=transport(delta,Y{},d,{(e.H*b).norm(),(e.P*b).norm(),ball(acb_realref((e.Q*b).v))});
                        bool ok=true;
                        for(int i=0;i<3;i++)if(!lt(maxb(end[i],delta[i]),w[i])){
                            w[i]=upper(2*maxb(end[i],delta[i]));ok=false;
                        }
                        if(ok)break;
                        require(k<11,"holomorphic transport");
                    }
                    delta=end;
                }
            }else{
                auto u=predict(Coeff(t.r,d),t.y,d,n);
                for(int l=0;l<3;l++)t.y[l]=mid(eval(u[l]));
                t.r=t.r+d;
            }
            if(last){
                if(certify)for(auto& v:delta)require(lt(v,two(-10)),"complex endpoint "+show(v));
                return t.y;
            }
        }
        throw runtime_error("map steps");
    }
};
struct Linear {Point f;Matrix D;};
Linear systemAt(Point x,int dim,int n,bool check){
    Point f(dim);Matrix D(dim,Point(dim));
    for(int i=0;i<(dim==3?2:4);i++){
        Map g(i,x);
        Y y=g.run(0,0,n,check,check);
        int start=i<2?0:3,sign=g.dir;
        for(int j=0;j<3;j++)f[start+j]=f[start+j]+sign*y[j];
        int u=i==0?0:i==3?4:1,v=i==0?3:i==3?5:2;
        for(int col:{u,v})if(col<dim){
            B d=two(check?-149:-65);
            Y a=g.run(col==u?d:B(0),col==v?d:B(0),n,check);
            Y b=g.run(col==u?-d:B(0),col==v?-d:B(0),n,check);
            for(int j=0;j<3;j++){
                B val=(a[j]-b[j])/(2*d);
                if(check)val=err(val,two(-10)*(2*two(88)*two(-122)+16*two(176)*two(-187)));
                D[start+j][col]=sign*val;
            }
        }
    }
    return {f,D};
}
Point Newton(Point x,int dim,int n){
    Linear e=systemAt(x,dim,n,false);auto C=inverse(e.D);
    for(int i=0;i<dim;i++)x[i]=mid(x[i]-dp(C[i],e.f));
    return x;
}
Point isolated(){
    Point x;
    for(auto s:{"0.25417520683843915702914430792087896882862491905205615382736057283012","-0.15277623110978882712946226686652441122570937897503062629669634941743","-0.33683604281759990348517700055273877008316459232184037066672104779996","-0.32480073838250270709104561221360378219286445916623223731202198973593","2.6061525614263624078650229302023042733505634922344859268204373405414","0.32818357613429768279280225546241376790363261831040093411427220497131"})x.push_back(num(s));
    return x;
}
Point inclusion(Point x,int dim,int n){
    auto l=systemAt(x,dim,n,true);
    auto C=inverse(l.D);
    B b=two(-187),bound;
    for(int i=0;i<dim;i++){
        B test=mag(dp(C[i],l.f)/b);
        for(int j=0;j<dim;j++){
            B v=-(i==j);
            for(int k=0;k<dim;k++)addmul(v,C[i][k],l.D[k][j]);
            test=test+mag(v);
        }
        bound=maxb(bound,test);x[i]=err(x[i],b);
    }
    require(lt(bound,B(1)/2),"image "+show(bound));
    return x;
}
