#pragma once
#include "ball.hpp"
// Second-order interval differentiation in the four active variables of each row.
// Symmetric Hessian in packed lower-triangular order.
struct Jet{
    B f,g[4],h[10];
    Jet()=default;
    explicit Jet(B v):f(v){}
    Jet(B v,int k):f(v){g[k]=1;}
};
Jet operator+(const Jet& x,const Jet& y){
    Jet r(x.f+y.f);
    for(int i=0;i<4;i++)r.g[i]=x.g[i]+y.g[i];
    for(int k=0;k<10;k++)r.h[k]=x.h[k]+y.h[k];
    return r;
}
Jet operator*(const Jet& x,const Jet& y){
    Jet r(x.f*y.f);
    for(int i=0,k=0;i<4;i++){
        r.g[i]=x.g[i]*y.f+x.f*y.g[i];
        for(int j=0;j<=i;j++,k++)
            r.h[k]=x.h[k]*y.f+x.f*y.h[k]+x.g[i]*y.g[j]+x.g[j]*y.g[i];
    }
    return r;
}
Jet unary(const Jet& x,B f,B d,B dd){
    Jet r(f);
    for(int i=0,k=0;i<4;i++){
        r.g[i]=d*x.g[i];
        for(int j=0;j<=i;j++,k++)r.h[k]=d*x.h[k]+dd*x.g[i]*x.g[j];
    }
    return r;
}
Jet inv(const Jet& x){B t=1/x.f;return unary(x,t,-sq(t),2*powb(t,3));}
Jet expj(const Jet& x){B a=ex(x.f);return unary(x,a,a,a);}
Jet cosj(const Jet& x){B a=cb(x.f);return unary(x,a,-sb(x.f),-a);}
struct Datum{B s,ds,y,dy,a,b,c,d;int group;};
using Vector=array<B,7>;
using Matrix=array<Vector,7>;
struct Chi {B q;Vector grad;Matrix H;};
struct Station{
    Datum rows[285];
    B co[285][6][3];
    Station(){
        ifstream f("torque.csv");string t;getline(f,t);
        for(int j=0;j<95;j++){
            getline(f,t);replace(t.begin(),t.end(),',',' ');istringstream ss(t);
            string id;ss>>id;int n=stoi(id.substr(3,4));
            B s=readB(ss),ds=readB(ss);
            for(int i=0;i<3;i++){
                auto& a=rows[j+95*i];
                a.s=s;a.ds=ds;a.group=3+(n>=6400)+(n>=6800)+(n>=6900);
                a.y=readB(ss);a.dy=readB(ss);
                a.a=B(array<string,3>{".376",".961",".722"}[i]);
                a.b=B(array<string,3>{"5.046","3.579","2.717"}[i]);
                a.c=B(array<string,3>{".824",".979",".324"}[i]);
                a.d=B(array<string,3>{"-1.216","-4.715","-2.862"}[i]);
                check(0<a.dy && 0<a.ds,"errors");
            }
        }
        check(!getline(f,t),"run count");
    }
    Chi eval(const Vector& p){
        Chi res;
        for(int i=0;i<7;i++){
            res.q=res.q+sq(p[i]);res.grad[i]=2*p[i];res.H[i][i]=2;
        }
        Jet z(p[0],0),e(p[1],1),g=Jet(1)+Jet(B(".005"))*Jet(p[2],2);
        for(int row=0;row<285;row++){
            auto& a=rows[row];
            Jet r(p[a.group],3);
            Jet f,df;
            for(int k=5;k>=0;k--){
                auto& c=co[row][k];
                df=df*z+f;
                f=f*z+Jet(c[0])+e*(Jet(c[1])+e*Jet(c[2]));
            }
            Jet s=Jet(a.s+B("3.9"))+z*Jet(B("1.4"));
            Jet freq=Jet(a.b)+Jet(a.c)*expj(s*Jet(a.d/1000));
            Jet scale=g*(Jet(a.a)+Jet(1-a.a)*cosj(freq*r*Jet(B(".035"))));
            Jet d=f*scale+Jet(-a.y),v=df*scale*Jet(a.ds/B("1.4"));
            Jet term=d*d*inv(Jet(sq(a.dy))+v*v);
            res.q=res.q+term.f;
            int ind[4]={0,1,2,a.group};
            for(int i=0,k=0;i<4;i++){
                B& b=res.grad[ind[i]];b=b+term.g[i];
                for(int j=0;j<=i;j++,k++){
                    B& t=res.H[ind[i]][ind[j]];t=t+term.h[k];
                }
            }
        }
        return res;
    }
    B certify(Vector p,B approx){
        auto center=eval(p);
        between(center.q-approx,"-1e-8","1e-8");
        B g2;for(auto& x:center.grad)g2=g2+sq(x);
        B delta("1e-5"),lambda(".1");
        check(4*g2<sq(lambda*delta),"gradient size");
        for(auto& x:p)x=widen(x,delta);
        Matrix h=eval(p).H;
        // Sylvester criterion via interval Schur complements on H - lambda I.
        for(int i=0;i<7;i++)h[i][i]=h[i][i]-lambda;
        for(int i=0;i<7;i++){
            check(0<h[i][i],"Hessian pivot "+to_string(i));
            for(int j=i+1;j<7;j++)for(int k=i+1;k<=j;k++)
                h[j][k]=h[j][k]-h[j][i]*h[k][i]/h[i][i];
        }
        cout<<"grad2 "<<g2<<" ";
        return hull(center.q-g2/(2*lambda),center.q);
    }
};
void profiles(){
    Station a;
    ifstream f("stations.in");B base,prev;
    string labels="NGGGGEEEEYYYYG";
    string ranges[]={"0","35.19","35.2","37.06","37.07","32.94","32.95","34.89","34.9","31.39","31.4","33.39","33.4","37"};
    for(int i=0;i<14;i++){
        char name;string r;f>>name>>r;
        check(name==labels[i]&&r==ranges[i],"station index "+to_string(i));
        Vector p;for(auto& x:p)x=readB(f);B q=readB(f);
        for(auto& row:a.co)for(auto& col:row)for(auto& x:col)x=readB(f);
        cout<<name<<" "<<r<<" ";B c=a.certify(p,q);
        if(!i){base=c;between(c,"275.11015","275.11016");}
        B d=c-base;cout<<"chi2 "<<c<<" delta "<<d<<"\n";
        if(i>0&&i<13){
            B t=(i-1)%4<2?B("2.705543454"):B("3.84");
            if(i%2)prev=d;
            else check(prev<t&&t<d,"delta bracket");
        }
        if(i==13)between(d,"3.7953","3.7954");
    }
    string x;check(!(f>>x),"station count");
}
