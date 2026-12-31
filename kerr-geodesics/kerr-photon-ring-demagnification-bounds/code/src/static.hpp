#pragma once
#include "kerr.hpp"
const string models[]={"Schw","Kerr","RN","Hayward","Bardeen","IE","Twin"};
const string ops[]={"Cubic","Quartic","EdGB","dCS"};
struct Case{B param,r,D,U;};
struct IE{
    B A,Ap,App;
    IE(B r,B l){
        B h=r-l,g=r-2+3*l,n=(h^3)*g,d=n+2*(r^3)-l*sq(r);
        B n1=3*sq(h)*g+(h^3),d1=n1+6*sq(r)-2*l*r;
        B n2=6*h*g+6*sq(h),d2=n2+12*r-2*l;
        A=n/d;Ap=(n1-A*d1)/d;App=(n2-A*d2-2*Ap*d1)/d;
    }
};
B ieR(B l){
    return solve(B("2.5"),3,[&](B r){IE v(r,l);return 2*v.A-r*v.Ap;},26);
}
array<Case,7> cases;
B dd[]={0,0,0,0};
void staticLaws(string seed){
    B r=B(27)/10,b=polarB(r),D=sizeD(r),G=gamY(Y(r,b));
    cases[0]={0,3,1,1};cases[1]={b,r,D,sq(G/pi())};
    B t=solve(0,B(1)/4,[&](B t){return D*sq(1+2*t)*(1-t)-1;});
    B h=3/(1+2*t);cases[2]={t*sq(h),h,D,1-2*t};
    for(int i:{3,4}){
        int m=i+1;
        B t=solve(0,i==3?B(".064"):B(".112"),[&](B t){return D*((1+t)^m)*(1-2*t)-1;});
        B h=3/root((1+t)^m),p=i==3?t*(h^3)/2:t*sq(h);
        check(pos(B(16)/27-p),"regular horizon");
        cases[i]={p,h,D,1-(10-m)*t/(1+t)};
    }
    B l0(seed),eps=pow2(65-prec);
    for(int sign:{-1,1}){
        B l=l0+sign*eps,R=ieR(l);
        check(pos(sign*(D-sq(R)/(27*IE(R,l).A))),"IE D bracket");
    }
    B l=hull(l0-eps,l0+eps),R=ieR(l);
    IE v(R,l);
    check(arb_contains_zero((sq(R)-27*D*v.A).a),"IE match");
    cases[5]={l,R,D,v.A-sq(R)*v.App/2};
    out("target/d",2*root(27*D));out("target/delta",root(D)-1);
    for(int i=0;i<6;i++){
        auto c=cases[i];string key="model/"+models[i]+"/";
        B g=pi()*root(c.U),w=expo(-g);
        out(key+"param",c.param);out(key+"r",c.r);out(key+"D",c.D);out(key+"U",c.U);
        out(key+"g",g);out(key+"w",w);
        if(i>1){
            check(i==3?neg(g-G):pos(g-G),"static order");
            out(key+"dg",g/G-1);out(key+"dw",expo(G-g)-1);
            out(key+"sigmaG",magB(G/g-1)/3);out(key+"sigmaW",magB(expo(g-G)-1)/3);
        }
    }
    // Static black-hole endpoints. The RN endpoint is outside the quoted summaries.
    for(int i:{2,3,4,5}){
        B Dm,Um;
        if(i==2){Dm=B(16)/27;Um=B(1)/2;}
        else if(i==5){B l=B(1)/10,r=ieR(l);IE v(r,l);Dm=sq(r)/(27*v.A);Um=v.A-sq(r)*v.App/2;}
        else{
            B t=solve(0,i==3?B(".064"):B(".112"),[&](B s){
                return i==3?27*s/2-B(16)/27*((1+s)^6):9*s-B(16)/27*((1+s)^5);});
            Dm=1/(((1+t)^(i+1))*(1-2*t));Um=1-(9-i)*t/(1+t);
        }
        out("end/"+models[i]+"/delta",root(Dm)-1);out("end/"+models[i]+"/g",pi()*root(Um));
    }
    dd[0]=-B(40)/729;dd[1]=B(1664)/19683;dd[2]=-B(4397)/10935;
    B du[]={-B(16)/81,B(1792)/2187,-B(416)/729,0};
    for(int i=0;i<4;i++){
        string key="linear/"+ops[i]+"/";
        B c=(du[i]-5*dd[i]/2)/2;
        out(key+"D",dd[i]);out(key+"U",du[i]);out(key+"dg",c);out(key+"dw",-pi()*c);
        out(key+"sigmaG",magB(c)/3);out(key+"sigmaW",pi()*magB(c)/3);
    }
}
// Fixed vertical diameter. Equal tolerance on a fractional shift and on anisotropy.
void precisionLaw(){
    B z=cases[1].param,r=cases[1].r,cap=sq(B(9999)/10000);
    auto top=[&](B p){return gamY(Y(r,z+sq(p)));};
    auto asym=[&](B p){
        B a=root(z+sq(p));Kerr k(a,p/a);k.p=p;k.z=z;
        return 1-k.width(1)/(2*root(27*cases[1].D));
    };
    for(int i=2;i<6;i++){
        B g=pi()*root(cases[i].U);
        for(int iota:{17,30}){
            B angle=pi()*iota/180,p=root(z)*sine(angle)/cosine(angle);
            B A=asym(p),gg=top(p);
            string key="fixed/"+to_string(iota)+"/"+models[i]+"/";
            check(pos(cap-z-sq(p)),"fixed inclination spin");
            out(key+"spin",root(z+sq(p)));out(key+"g",gg);out(key+"A",A);
            out(key+"sigmaG",big(A,magB(gg/g-1))/3);
            out(key+"sigmaW",big(A,magB(expo(g-gg)-1))/3);
        }
        // A free angular mass scale gives an exact polar impostor.
        B rs=solve(B("2.415"),3,[&](B t){return gamY((sq(t)-1)/(sq(t)-3))-g;},80);
        check(pos(cap-polarB(rs)),"free scale");
        out("free/"+models[i]+"/spin",root(polarB(rs)));
        out("free/"+models[i]+"/scale",root(cases[i].D/sizeD(rs)));
        for(int j:{0,1}){
            string key="minimax/"+models[i]+(j?"/W":"/G");
            auto gap=[&](B p){return j?1-expo(g-top(p)):top(p)/g-1;};
            if(i!=3){out(key,magB(gap(0))/3);continue;}
            // Evaluate strictly at bracketing endpoints. No Newton step on a wide input ball.
            B loc=solve(B(".1"),B(".55"),[&](B p){return asym(p)-gap(p);},80);
            check(pos(cap-z-sq(loc))&&pos(gap(loc)),"minimax location");
            out(key,gap(loc)/3);out(key+"p",loc);
        }
    }
}
struct Dual {
    B val,der;
    Dual(B x,B y=0):val(x),der(y){}
    Dual(long x):val(x){}
};
Dual operator+(Dual x,Dual y){return Dual(x.val+y.val,x.der+y.der);}
Dual operator-(Dual x,Dual y){return Dual(x.val-y.val,x.der-y.der);}
Dual operator*(Dual x,Dual y){return Dual(x.val*y.val,x.val*y.der+y.val*x.der);}
Dual operator/(Dual x,Dual y){return Dual(x.val/y.val,(x.der*y.val-x.val*y.der)/sq(y.val));}
B twinH;
array<Dual,3> systemF(Dual r,Dual l,Dual h){
    Dual x=r-l,g=r-h,n=x*x*x*g,d=n+2*r*r*r-l*r*r;
    Dual n1=3*x*x*g+x*x*x,d1=n1+6*r*r-2*l*r;
    Dual n2=6*x*g+6*x*x,d2=n2+12*r-2*l;
    Dual A=n/d,Ap=(n1-A*d1)/d,App=(n2-A*d2-2*Ap*d1)/d;
    return {2*A-r*Ap,r*r/(27*A)-Dual(cases[1].D),A-r*r*App/2-Dual(cases[1].U)};
}
void twin(const vector<string>& seeds){
    B m[3],box[3],radius=pow2(64-prec),R[3][3],J[3][3];
    for(int i=0;i<3;i++){
        B v(seeds[48+i]);arb_get_mid_arb(m[i].a,v.a);
        box[i]=hull(m[i]-radius,m[i]+radius);
        for(int j=0;j<3;j++)R[i][j]=B(seeds[51+3*i+j]);
    }
    auto F=systemF(m[0],m[1],m[2]);
    for(int j=0;j<3;j++){
        auto v=systemF(Dual(box[0],j==0),Dual(box[1],j==1),Dual(box[2],j==2));
        for(int i=0;i<3;i++)J[i][j]=v[i].der;
    }
    for(int i=0;i<3;i++){
        B residual,lip;
        for(int j=0;j<3;j++){
            residual=residual+R[i][j]*F[j].val;
            B t=i==j;
            for(int k=0;k<3;k++)t=t-R[i][k]*J[k][j];
            lip=lip+magB(t);
        }
        check(pos(radius/2-magB(residual))&&pos(B(1)/2-lip),"twin contraction");
    }
    B r=box[0],l=box[1],h=box[2];twinH=h;
    // Complete squares for D4, then Descartes after r = h + t.
    check(pos(l)&&pos(h-l)&&pos(r-h),"horizons");
    B a2=3*l*(l+h)-l;
    check(pos(a2-sq(2-3*l-h)/4-l*sq(3*h+l)/(4*h)),"twin regularity");
    check(pos(4*h-4*l+1)&&pos(6*sq(h-l)+3*h-4*l)&&
          pos(8*((h-l)^3)+4*sq(h)-21*h*l+3*sq(l)),"Descartes upper");
    check(neg(2*((h-l)^4)-4*(h^3)+5*h*sq(l)-15*sq(h)*l),"Descartes lower");
    cases[6]={l,r,cases[1].D,cases[1].U};
    out("twin/l",l);out("twin/h",h);out("twin/r",r);
    B b=cases[1].param,rp=cases[1].r,bc=root(27*cases[1].D);
    B delta=pi()+2*root(b)*(rp+1)/(rp-1)*ell('K',b/sq(bc))/bc;
    B tau=2*bc*ell('E',b/sq(bc));
    check(pos(delta-pi())&&pos(2*pi()-delta)&&pos(pi()*bc-tau),"polar observables");
    out("twin/KerrTau",tau);out("twin/KerrDelta",delta);
    out("twin/staticTau",pi()*bc);out("twin/staticDelta",pi());
    out("twin/sigmaDelta",(delta/pi()-1)/3);out("twin/sigmaTau",(1-tau/(pi()*bc))/3);
}
