#include "base.hpp"
struct State{ B r; Y y; };
int steps=0;
B rootQ(B h,B p,int c){
    F f(c==1?B(0):a(),h,p,0,c);
    if(c==1)return -f.N/f.Q;
    B g=5*a()*(a()+3)*(6-a())*(2*a()+3)/1728;
    B b=-9*sqr(a()-2)*g/(4*f.T);
    return (-f.Q-sqrt(sqr(f.Q)-4*b*f.N))/(2*b);
}
State germ(B h,B p,int c,int dir,int n,int scale2=14){
    B q=rootQ(h,p,c), r=c==1?B(0):a(), R=two(-scale2),rho=two(c==1?-11:-9);
    F f(r,h,p,q,c);
    B lam=f.Q/f.k,gap=(c==1?1:2)-lam,z;
    require(gap.pos()&&(c==1||lt(1,lam))&&lt(f.S,0)&&lt(f.T,0),"germ "+show(lam)+" S "+show(f.S));
    if(c==2)z=predict(Coeff(r,1,c),{h,p,q},1,1,c,lam)[2][1];
    auto tube=[&](B d,B e){
        Z y=disk(d);
        return local(Z(r)+y,Z(h)+y*(Z(p)+y*(Z(q)/2+y*Z(z)/6))+disk(e*d*d/2),
                     Z(p)+y*(Z(q)+y*Z(z)/2)+disk(d*e),Z(q)+y*Z(z)+disk(e),c==2);
    };
    Local t=tube(R,rho),b=tube(c==2?R*64:R,0);
    B lip=(t.Gq-Z(lam)).norm()+R*t.Gp.norm()+R*R*t.Gh.norm()/2;
    B loss=b.G.norm()/(c==2?64*63:1);
    require(lt(loss+rho*lip,gap*rho),"germ loss "+show(loss)+" lip "+show(lip)+" gap "+show(gap));
    B d=dir*R/16,rem=rho*two(-4*(n+1))*16/15;
    Triple u=predict(Coeff(r,d,c),{h,p,q},d,n,c,lam);
    Y v; for(int i=0;i<3;i++)v[i]=err(eval(u[i]),rem);
    return {r+d,v};
}
// Given upper bounds for d*D Phi use a scalar exponential for the last row.
// The horizontal components are integrated against a uniform envelope.
Y transport(Y e,Y loss,B d,Y J){
    B h=mag(d),mu=upper(J[2]),E=upper(expb(mu));
    B phi=absval(mu).pos()?upper((expb(mu)-1)/mu):B(1);
    B A=upper(e[0]+loss[0]+h*(e[1]+loss[1])),P=upper(e[1]+loss[1]);
    B c=mag(J[0])*h+mag(J[1]);
    B b=mag(J[0])*A+mag(J[1])*P+loss[2];
    require(lt(phi*c*h,1),"comparison feedback "+show(phi*c*h));
    B q=maxb(e[2],(E*e[2]+phi*b)/(1-phi*c*h));
    B end=upper(E*e[2]+phi*(b+c*h*q));
    return {upper(A+h*h*q),upper(P+h*q),end};
}
struct Guard {
    B T,S; Y J;
    Guard(B r,Y y,B d,int sign=-1){
        auto f=field(r,y); T=f.T;S=f.S;
        require(lt(T,0)&&(!sign||lt(0,sign*S))&&f.k.nz(),"trace "+show(r)+" "+show(T)+" "+show(S));
        J={d*f.H/f.k,d*f.P/f.k,d*f.Q/f.k};
    }
};
Y pointStep(State& t,B d,int n,int sign=-1){
    Coeff c(t.r,d);auto u=predict(c,t.y,d,n);
    Y loss=defect(c,u,d),e,y,w,end;
    for(int j=0;j<3;j++){
        e[j]=rad(t.y[j]);
        y[j]=range(u[j]);
        w[j]=upper(2*e[j]+two(-n*2));
    }
    B r=err(t.r+d/2,d/2);
    for(int trial=0;trial<14;trial++){
        Y box;for(int j=0;j<3;j++)box[j]=err(y[j],w[j]);
        Guard g(r,box,d,0);
        if(sign&&!lt(0,sign*g.S)){
            Trace tr(c,u[0],u[1],u[2]);
            B S=err(range(tr.S),2*w[0]+mag(3-5*r/2)*w[1]+mag(9*sqr(r-2)/4)*w[2]);
            require(lt(0,sign*S),"refined S "+show(r)+" "+show(S));
        }
        Y b=loss;b[2]=mag(b[2]/(field(r,box).k*g.T));
        end=transport(e,b,d,g.J);
        bool ok=true;
        for(int j=0;j<3;j++)if(!lt(maxb(e[j],end[j]),w[j])){
            ok=false;w[j]=upper(maxb(e[j],end[j])*B(5)/4+two(-n*3));
        }
        if(ok){
            for(int j=0;j<3;j++)t.y[j]=err(eval(u[j]),end[j]);
            t.r=t.r+d;++steps;return box;
        }
    }
    throw runtime_error("point enclosure "+show(t.r));
}
void to(State& t,B target,int n,int sign=-1,double frac=.115,double cap=.032){
    int dir=dbl(target-t.r)>0?1:-1;
    for(int j=0;j<4000;j++){
        double r=dbl(t.r);
        double h=min({cap,frac*r,frac*abs(dbl(a()-t.r))});
        bool last=h>=abs(dbl(target-t.r));
        B d;arb_set_d(d.v,h*dir); if(last)d=target-t.r;
        pointStep(t,d,n,sign);
        if(last){t.r=target;return;}
    }
    throw runtime_error("steps");
}
struct J {
    B a,b,c;
    J(slong n=0):a(n){}
    J(B x,B y=0,B z=0):a(x),b(y),c(z){}
};
J operator+(J x,J y){return {x.a+y.a,x.b+y.b,x.c+y.c};}
J operator-(J x,J y){return {x.a-y.a,x.b-y.b,x.c-y.c};}
J operator-(J x){return J(0)-x;}
J operator*(J x,J y){return {x.a*y.a,x.b*y.a+x.a*y.b,x.c*y.a+x.b*y.b+x.a*y.c};}
J operator/(J x,J y){
    B a=x.a/y.a,b=(x.b-y.b*a)/y.a;
    return {a,b,(x.c-y.c*a-y.b*b)/y.a};
}
J jet(B r,Y u,B z){
    auto f=Field<J>({r,1},{u[0],u[1],u[2]/2},{u[1],u[2],z/2},{u[2],z},2);
    return f.N/f.k;
}
struct End {B A,lam,z,w;Y y;};
End terminal(State t,B extra=0){
    B x=a()-t.r;
    require(x.pos(),"terminal distance");
    B y=span(t.r,a());
    B z=-jet(t.r,t.y,0).a/x;
    B w=(z-jet(t.r,t.y,z).b)/x;
    B b=upper(4*x*mag(w)+100*x+extra);
    for(int it=0;it<10;it++){
        B Z=err(z,b);
        Y u=t.y;
        for(int j=2;j>=0;j--)u[j]=err(u[j],x*mag(j==2?Z:u[j+1]));
        auto f=field(y,u,2);
        B lam=f.Q/f.k,gap=lam-1,nu=2-lam;
        require(lt(f.T,0)&&lt(f.S,0)&&gap.pos()&&nu.pos(),"terminal lambda "+show(lam));
        B want=mag(jet(y,u,z).b-z);
        if(!lt(want,gap*b)){b=upper(2*want/gap);continue;}
        auto e=Field<J>({y,1},{u[0],u[1],u[2]/2},{u[1],u[2],Z/2},{u[2],Z},2);
        B H=2*(e.N/e.k).c,dlam=(e.Q/e.k).b;
        B E=expb(err(0,x*mag(dlam)));
        B A=expb(nu*logb(x))*(E*w-E*H/nu);
        u[1]=t.y[1]+x*(t.y[2]+x*Z/2);
        u[0]=t.y[0]+x*(t.y[1]+x*(t.y[2]/2+x*Z/6));
        return {A,lam,Z,w,u};
    }
    throw runtime_error("terminal cone");
}
B speed(B r,Y y){return (7*y[1]+(6+r)*y[2])/2;}
B beta(B r){
    B Q=(17*r/6-1)/(9*sqr(r-2)/4);
    B W=5*(r+3)*(r*(6-r)*(2*r+3)*Q-63-r*(27-r))/1728;
    return (9*sqr(r-2)/4)*W/(r*(6-r)*(13*r-18)/768*((7+(r+6)*Q)/2));
}
struct Collision {B rc,exponent,s,v,gamma;};
Collision corner(State t,int sign){
    B R=t.r;auto f=field(R,t.y);
    B T=-f.T,S=-f.S;
    B dr=upper(2*T/speed(R,t.y));
    B r=span(R,R+dr), h0=t.y[0],p0=t.y[1],q0=t.y[2];
    B q=err(q0,mag(q0)/10000);
    B p=p0+span(0,dr)*q,h=h0+span(0,dr)*p;
    B D=9*sqr(r-2)/4,k=r*(6-r)*(13*r-18)/768,v=speed(r,{h,p,q});
    B W=5*(r+3)*(r*(6-r)*(2*r+3)*q-(63+r*(27-r))*p)/1728;
    B C=((41*r*r+312*r-756)*q-8*(21+r)*p)/1536,L=4*h-2*r*p;
    B s=-2*h+(5*r/2-3)*p-D*q,be=D*W/(k*v);
    B gamma=(p/2+(6-2*r)*q-D*(C-L*s)/k)/v;
    B m=upper(2*(mag(S)+mag(gamma)*T/be));
    B Q=(-2*h+(5*r/2-3)*p+err(0,m))/D;
    require(T.pos()&&k.pos()&&D.pos()&&W.pos()&&v.pos()&&lt(T/v,dr)&&be.pos()
        &&arb_contains_interior(q.v,Q.v),"corner tube "+show(T)+" S "+show(S)+" q "+show(q)+" Q "+show(Q));
    if(sign)require(lt(0,sign*S)&&lt(0,sign*gamma),"barrier "+show(S)+" "+show(gamma));
    B rc=R+T/v;
    return {rc,beta(rc),S,v,gamma};
}
Collision approach(State& t,int n,int sign,B distance){
    for(int i=0;i<2000;i++){
        auto f=field(t.r,t.y);
        B v=speed(t.r,t.y), d;
        double h=min(.025,.105*abs(dbl(t.r-a())));
        if(v.pos()){
            B delta=-f.T/v;
            if(lt(delta,distance))return corner(t,sign);
            h=min(h,.105*dbl(delta));
        }
        arb_set_d(d.v,h);pointStep(t,d,n,-sign);
    }
    throw runtime_error("no collision");
}
