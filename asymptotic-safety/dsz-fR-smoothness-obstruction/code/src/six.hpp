#include "shoot.hpp"
void afterStep(State& t,B d,int n){
    Coeff c(t.r,d);auto u=predict(c,t.y,d,n);
    Y loss=defect(c,u,d),e,y,w,end;
    for(int j=0;j<3;j++){
        e[j]=rad(t.y[j]);
        y[j]=range(u[j]);
        w[j]=upper(2*e[j]+two(-48));
    }
    B r=err(t.r+d/2,d/2);
    Trace tr(c,u[0],u[1],u[2]);
    for(int trial=0;trial<14;trial++){
        Y box;for(int j=0;j<3;j++)box[j]=err(y[j],w[j]);
        auto f=field(r,box);
        B S=err(range(tr.S),2*w[0]+mag(3-5*r/2)*w[1]+mag(9*sqr(r-2)/4)*w[2]);
        require(S.pos()&&f.T.pos()&&lt(f.k,0),"right traces "+show(r)+" "+show(f.T)+" "+show(S)+" "+show(w[2]));
        Y b=loss;b[2]=mag(b[2]/(f.k*f.T));
        end=transport(e,b,d,{d*f.H/f.k,d*f.P/f.k,d*f.Q/f.k});
        bool ok=true;
        for(int j=0;j<3;j++)if(!lt(maxb(e[j],end[j]),w[j])){
            ok=false;w[j]=upper(maxb(e[j],end[j])*B(5)/4+two(-60));
        }
        if(ok){
            for(int j=0;j<3;j++)t.y[j]=err(eval(u[j]),end[j]);
            t.r=t.r+d;++steps;return;
        }
    }
    throw runtime_error("right enclosure "+show(t.r));
}
State reach(Point x){
    B R=x[4],P=x[5];movableDisk(R,P,two(-21),0);
    State t=moving(R,P,mid(R+two(-25)),53);
    B target=6-two(-16);
    for(int i=0;i<20000;i++){
        auto f=field(t.r,t.y);
        double h=min({.015,.15*dbl(t.r-R),6/abs(dbl(f.Q/f.k)),.12*dbl(6-t.r)});
        bool last=h>=dbl(target-t.r);
        B d;arb_set_d(d.v,h);if(last)d=target-t.r;
        afterStep(t,d,24);

        if(last){t.r=target;return t;}
    }
    throw runtime_error("six steps");
}
void six(State t){
    B x=6-t.r,r=span(t.r,6);
    B q=err(t.y[2],two(-11));
    B p=t.y[1]+span(0,x)*q,h=t.y[0]+span(0,x)*p;
    auto f=F(r,h,p,q);
    B k=r*(13*r-18)/768;
    B g=F(r,h,p,t.y[2]).N/k;

    require(f.S.pos()&&f.T.pos()&&lt(3500,f.Q/k)&&lt(mag(g),two(-11)*(f.Q/k)),"six invariant");

    B H=t.y[0]+x*(t.y[1]+x*q/2),P=t.y[1]+x*q;
    B lam=F(6,H,P,0).Q/(B(360)/768);
    require(lt(num("3581.54"),lam)&&lt(lam,num("3581.55")),"six exponent");
    cout<<"six_entry "<<decimal(t.y[0],15)<<" "<<decimal(t.y[1],15)<<" "<<decimal(t.y[2],15)<<endl;
    cout<<"six "<<decimal(H,10)<<" "<<decimal(P,6)<<" lambda 3581.54 3581.55"<<endl;
}
