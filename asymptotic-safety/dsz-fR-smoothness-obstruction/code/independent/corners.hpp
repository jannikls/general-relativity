#include "shooting.hpp"
// Use -T as clock only in the final trap. Avoid integrating into a pole.
struct Hit{A r,beta,gamma;};
Hit hit(Path y,int digits,int sign){
    for(int j=0;j<1800;j++){
        State u=y.point();A v=velocity(y.r,u);
        F f=field(y.r,u);
        double d=min(.012,.115*(y.r-a0()).val());
        if(0<v){
            A t=-f.t,tau=t/v;
            check(0<t,"incoming T");
            if(tau<pow2(-digits)){
                A length=up(3*tau),x=band(0,length),r=y.r+x;
                A q=inflate(u[2],pow2(digits>80?-73:-26)),p=u[1]+x*q,h=u[0]+x*p;
                A V=velocity(r,{h,p,q});F g(r,h,p,q);
                A B=g.D*g.u/(g.k*V);
                A gamma=(p/2+(6-2*r)*q-g.D*(g.v-g.L*g.s)/g.k)/V;
                check(0<V&&0<B&&0<g.D&&g.k<0&&t/V<length,"corner");
                A m=up(norm(f.s)+norm(gamma)*t);
                A qbar=(inflate(0,m)-2*h-g.c*p)/g.D;
                check(arb_contains_interior(q.t,qbar.t),"q face");
                if(sign)check(0<sign*(-f.s)&&0<sign*gamma&&B<1,"sign");
                A R=y.r+t/V;
                Hit obj{R,beta(R),gamma};
                cout<<"collision "<<str(R,28)<<" beta "<<str(obj.beta,24)<<" gamma "<<str(gamma,8)<<endl;
                return obj;
            }
            d=min(d,.121*tau.val());
        }
        advance(y,dbl(d),digits>70?72:54,0);
    }
    throw runtime_error("collision distance");
}
void center(){
    A h=pi2()*299/10000,p=-pi2()*364/10000;
    Path y=germ(h,p,1,1,57);
    A q=qroot(0,h,p,1);
    cout<<"origin g2 "<<str(q/(2*pi2()),26)<<" printed second "<<str((q+6144*h*h*h/(13824*h*(h+p)-63*(3*h+13*p)))/pi2(),25)<<endl;
    // Evaluate the frozen e2 at finite distances on the actual incoming shot.
    for(int i:{8,12,16,20,24}){
        march(y,a0()-pow2(-i),96,-1,.13,.013);
        A eval=field(a0(),y.point(),2).rhs()/pi2();
        check(0<(i==8?1:-1)*eval,"offset sign");
        cout<<"offset "<<i<<" e2 "<<str(field(a0(),y.point(),2).rhs()/pi2(),14)<<endl;
    }
    march(y,a0()-pow2(-88),96,-1,.13,.013);
    auto v=limit(y);cout<<"A "<<str(v.amp,25)<<" lambda "<<str(v.lambda)<<" h "<<str(v.h)<<" p "<<str(v.p)<<endl;
    near(v.amp,"9.459957804166823703746","5e-22");
    Path t=germ(v.h,v.p,2,1,56);
    march(t,dec("2.64"),60,-1,.13,.002);
    A root=dec("2.640294847052930672429"),left=root-pow2(-71),right=root+pow2(-71);
    for(int i=0;i<500;i++){
        A d=min(pow2(-20),left-t.r);
        advance(t,d,18,0,nullptr,true);
        if(!(t.r<left))break;
    }
    check(norm(t.r-left)<pow2(-170)&&field(t.r,t.point()).s<0,"S left");
    advance(t,right-t.r,38,0,nullptr,true);check(0<field(t.r,t.point()).s,"S right");
    cout<<"scalar bracket "<<str(band(left,right),23)<<endl;
    auto c=hit(t,65,-1);near(c.r,"2.665722622133357058908","5e-22");
}
A algebraic(){
    A a=dec("2.7"),b=dec("2.8");
    for(int i=0;i<202;i++){
        A m=mid((a+b)/2),z=beta(m);
        if(z<1)a=m;else if(1<z)b=m;else throw runtime_error("indeterminate");
    }
    A r=band(a,b);
    near(r,"2.704173318807208915057","5e-22");
    cout<<"beta_one "<<str(r,46)<<endl;
    return r;
}
void samples(){
    auto a=match({".26848072161091","-.17512670205701","-.36597066400340","-.0364"},false);
    auto c=hit(germ(a[1],a[2],2,1,50),63,1);
    near(a[0]/pi2(),"0.027202784498766485942","5e-22");near(c.r,"2.406947629078687452026","5e-22");
    auto b=match({".24946753840747","-.14431629158526","-.32627139543018","-.0316"},false);
    auto d=hit(germ(b[1],b[2],2,1,50),61,0);
    near(b[0]/pi2(),"0.025276346271784893317","5e-22");near(d.r,"2.72045751","5e-9");check(1<d.beta,"side");
}
void critical(){
    V x={dec(".25003917456696"),dec("-.14538885399034"),dec("-.32759327752632"),
        pi2()*dec("-.0317711463143859114567025450186309027091242538309433")};
    for(int n:{33,52,80})x=refine(x,false,n,false);
    strip=true;
    V whole=refine(x,false,83,true);
    strip=false;
    cout<<"slope "<<str(whole[3]/pi2(),53)<<endl;
    near(whole[3]/pi2(),"-.03177114631438591145670254501863090270912425383","5e-48");
    shoot(0,whole[0],whole[3],48,false);
    shoot(1,whole[1],whole[2],48,false);
    Hit midHit=hit(germ(whole[1],whole[2],2,1,62),51,0);
    check(midHit.gamma<0,"nonvanishing");
    A r=algebraic();
    for(int side:{-1,1}){
        V u=x;u[3]=x[3]+side*halfSlope();
        u=refine(u,false,82,false);
        u=refine(u,false,84,true);
        for(int i=0;i<3;i++)check(norm(u[i]-x[i])<pow2(-160),"strip subset");
        auto k=hit(germ(u[1],u[2],2,1,76),94,0);
        A distance=side*(k.r-r);
        cout<<"side "<<side<<" gap "<<str(distance,12)<<endl;
        check(dec("8e-49")<distance&&distance<dec("8.4e-49")&&k.gamma<0,"crossover");
    }
}
