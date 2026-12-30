#include "series.hpp"
#include "analytic.hpp"
Basis point(0);
void signs(const Series& s,const F& f,State rad,int sign){
    check(f.k<0||0<f.k,"k");
    if(s.c==3)return;
    check(0<(sign==1?1:-1)*f.t,"T failed "+str(s.r)+" "+str(f.t));
    if(sign)check(0<sign*inflate(s.range(s.S),2*rad[0]+norm(f.c)*rad[1]+norm(f.D)*rad[2]),"S failed "+str(s.r));
}
State pad(State u,State e){for(int i=0;i<3;i++)u[i]=inflate(u[i],e[i]);return u;}
// Singular starts use the cleared defect with an algebraic barrier on the error.
void start(Path& y,A d,int N,int c){
    if(c!=3)y.coeff[0][2]=qroot(y.r,y.coeff[0][0],y.coeff[0][1],c);
    if(c==2)check(1<field(y.r,y.coeff[0],2).lam(),"indicial sheet");
    Series s(y,d,N,c);
    A x=band(0,d),r=y.r+x,h=norm(d),delta=s.residual();
    State tube=s.tube();
    A trial=pow2(-100);
    for(int it=0;it<10;it++){
        State rad{h*h*trial/2,h*trial,trial};
        F f=field(r,pad(tube,rad),c);
        signs(s,f,rad,-1);
        A feedback,loss,margin;
        if(c==3){
            A cost=norm((6+y.r)/2)+2*h;
            A v=inflate(s.range(s.T),trial*cost);
            A ds=norm(f.D)+norm(f.c)*h+h*h;
            A du=norm(f.f)*h+norm(f.g);
            A dl=2*h*h+2*norm(r)*h;
            feedback=norm(1/f.k)*(h*(norm(f.l)*h+norm(f.m)+dl*norm(f.s)+norm(f.L)*ds)
                        +norm(1/v)*(du*norm(f.s)+norm(f.u)*(ds+cost*norm(f.s/v))));
            loss=norm(delta/(v*f.k));margin=dec(".995")-feedback;
            check(0<v,"Tbar");
            // S/x sign by integration and q error (first use exponent 1 with
            // an initial derivative error bounded directly by the same strict inequality).
        }else{
            auto u=f.jac(r);
            feedback=h*norm(u[1])+h*h*norm(u[0])/2;
            loss=norm(delta/(f.t*f.k));
            margin=(c==1?A(0):dec("1.99"))-up(u[2])-feedback;
        }
        check(0<margin,"start margin "+str(margin));
        if(loss<trial*margin){
            A b=up(loss/margin);
            if(c==3){
                V v=s.S[0];v.erase(v.begin());
                check(0<inflate(polyRange(v)/d,(norm(f.D)+h*norm(f.c)+h*h)*b/h),"Sbar");
            }
            s.commit(y,{h*h*b/2,h*b,b});return;
        }
        trial=up(2*loss/margin);
    }
    throw runtime_error("germ enclosure");
}
// Comparison on ordinary segments, closing the integral inequalities for
// absolute errors. Damping of q is retained for stiff forward integration.
void advance(Path& y,A d,int n,int sign=-1,ComplexTrack* delta=nullptr,bool monotone=false){
    Series s(y,d,n,0);
    A r=y.r+band(0,d),h=norm(d),defect=s.residual();
    State e=y.err,w=s.tube(),trial;
    for(int i=0;i<3;i++)trial[i]=up(3*e[i]+pow2(-150));
    for(int it=0;it<12;++it){
        F f=field(r,pad(w,trial));
        signs(s,f,trial,sign);
        if(monotone){
            State Y=pad(w,trial);check(0<(2*r-6)*Y[2]-Y[1]/2+f.D*f.rhs(),"S derivative");
        }
        State g=f.jac(r);
        A mu=up(d*g[2]),m=up(ex(mu)),psi;
        if(arb_is_zero(mu.t))psi=1;
        else {arb_expm1(psi.t,mu.t,prec);psi=up(psi/mu);}
        A H=norm(d*g[0]),P=norm(d*g[1]);
        A b=up(norm(d*defect/(f.k*f.t))+H*(e[0]+h*e[1])+P*e[1]),a=up(h*P+h*h*H/2);
        check(psi*a<1,"feedback "+str(r));
        A q=max(e[2],up((m*e[2]+psi*b)/(1-psi*a)));
        State end={up(e[0]+h*e[1]+h*h*q/2),up(e[1]+h*q),up(m*e[2]+psi*(a*q+b))};
        bool ok=true;
        for(int i=0;i<3;++i)if(!(end[i]<trial[i])){trial[i]=up(2*end[i]);ok=false;}
        if(ok){if(delta)delta->step(r,pad(w,trial),d);s.commit(y,end);return;}
    }
    throw runtime_error("step failed "+str(y.r));
}
Path germ(A h,A p,int chart,int dir,int n){
    A r=chart==1?A(0):chart==2?a0():h;
    State y=chart==3?State{-(6+r)*p/6,p,p*qr(r)}:State{h,p,0};
    Path obj(point,r,y);
    start(obj,dir*pow2(chart==3?-16:chart==2?-12:-11),n,chart);
    return obj;
}
void march(Path& y,A end,int n,int sign=-1,double frac=.14,double cap=.019,A mov=0,ComplexTrack* delta=nullptr){
    int dir=y.r<end?1:-1;
    for(int j=0;j<8000;++j){
        double r=y.r.val();
        double h=min({cap,frac*r,frac*abs((y.r-a0()).val())});
        if(0<mov)h=min(h,frac*abs((mov-y.r).val()));
        if(h>=abs((end-y.r).val())){
            advance(y,end-y.r,n,sign,delta);y.r=end;return;
        }
        advance(y,dbl(h*dir),n,sign,delta);
    }
    throw runtime_error("march");
}
// End chart at a. The w equation is integrated against its exact power to bound A.
struct Result{A amp,lambda,h,p;};
Result finish(A r,State y,A z,A w){
    A x=a0()-r,span=band(0,x),t=r+span;
    A width=up(3*x*(norm(w)+5));
    for(int j=0;j<8;++j){
        A Z=inflate(z,width);
        State u=y;
        u[2]=y[2]+span*Z;u[1]=y[1]+span*u[2];u[0]=y[0]+span*u[1];
        auto J=along(t,u,Z,2);
        Jet lam=J.lam();
        A H=J.rhs().s,nu=2-lam.f;
        check(J.t.f<0&&J.s.f<0&&1<lam.f&&lam.f<2,"terminal chart");
        A need=up(x*(norm(w)+norm(H)/nu)/(lam.f-1));
        if(need<width){
            A c=ex(inflate(0,x*norm(lam.d)));
            return {powr(x,nu)*(c*w-c*H/nu),lam.f,y[0]+x*(y[1]+x*(y[2]/2+x*Z/6)),y[1]+x*(y[2]+x*Z/2)};
        }
        width=up(need*10/9);
    }
    throw runtime_error("terminal comparison");
}
Result limit(const Path& y){
    State u=y.point();
    A z=field(y.r,u).rhs();
    A w=along(y.r,u,z,0).rhs().d;
    return finish(y.r,u,z,w);
}
