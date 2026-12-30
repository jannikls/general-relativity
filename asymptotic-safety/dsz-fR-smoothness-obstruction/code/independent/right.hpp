#include "rectangle.hpp"
// Backward scalar barriers. For inputs h,p in the cells below and any assigned
// terminal S in [1/50,1/5], the scalar S equation can be solved towards 6.
// Forward integration of p,q maps the h,p function box into itself.
void beyond(A h,A p){
    A d=A(1)/4096,top=A(1)/5,bot=A(1)/50;
    A maxq=0,minq=9,maxlow=-999,minhigh=999;
    for(int i=0;i<12288;i++){
        A r=6+i*d+band(0,d),H=h+band(0,20*d),P=p+band(0,4*d);
        F f(r,H,P,0);
        auto q=[&](A s){return (s-f.s)/f.D;};
        A Q=q(band(bot,top));
        check(0<f.t&&0<P&&P<20&&0<Q&&Q<4,"forward bound "+str(r)+" "+str(Q));
        auto g=[&](A s){
            A t=q(s);F u(r,H,P,t);
            return u.k*((2*r-6)*t-P/2)+u.D*(u.v+(u.u/u.t-u.L)*s);
        };
        A low=g(bot),high=g(top);
        check(low<0&&0<high,"scalar face "+str(r)+" "+str(low)+" "+str(high));
        maxlow=max(maxlow,up(low));minhigh=min(minhigh,-up(-high));
        minq=min(minq,-up(-Q));maxq=max(maxq,up(Q));
        h=h+d*P;p=p+d*Q;
    }
    check(dec("55.28")<h&&h<dec("55.32")&&dec("15.48")<p&&p<dec("15.52"),"r9 data");
    check(maxlow<(-54)&&247<minhigh,"r9 barriers");
    cout<<"right9 h "<<str(h,10)<<" p "<<str(p,10)<<" q extrema "<<str(minq,9)<<" "<<str(maxq,9)
        <<" faces "<<str(maxlow,8)<<" "<<str(minhigh,8)<<endl;
}
void six(A R,A P){
    Path y=germ(R,P,3,1,39);
    A end=6-pow2(-17);
    for(int i=0;i<16000;i++){
        F f=field(y.r,y.point());
        double d=min({.016,.13*(y.r-R).val(),5.3/abs(f.lam().val()),.09*(6-y.r).val()});
        if(d>=(end-y.r).val()){advance(y,end-y.r,27,1);y.r=end;break;}
        advance(y,dbl(d),27,1);
    }
    A x=6-y.r;
    check(0<x&&x<pow2(-16),"six steps");
    State v=y.point();A t=band(0,x),r=y.r+t,b=pow2(-12),q=inflate(v[2],b),p=v[1]+t*q,h=v[0]+t*p;
    F all(r,h,p,q,6),bottom(r,h,p,v[2]-b,6),top(r,h,p,v[2]+b,6);
    check(0<all.t&&0<all.s&&bottom.rhs()<0&&0<top.rhs(),"trap6");
    A H=v[0]+x*(v[1]+x*q/2),P6=v[1]+x*q,Q=qroot(6,H,P6,6);
    F f(6,H,P6,Q,6);
    check(0<f.s&&0<f.t&&dec("3581.54")<f.lam()&&f.lam()<dec("3581.55"),"exponent");
    near(H,"17.2617030151","5e-11");near(P6,"9.608023","5e-7");
    A wrong=-256*(H-3*P6)*(H-6*P6+18*Q)/15;
    cout<<"six steps "<<y.steps<<" h "<<str(H,18)<<" p "<<str(P6,15)<<" q "<<str(Q,14)<<" S "<<str(f.s,10)
        <<" lambda "<<str(f.lam(),15)<<" printed_e3_scaled "<<str(wrong,10)<<endl;
    check(0<wrong,"printed e3");
    beyond(H,P6);
}
