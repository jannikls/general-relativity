#pragma once
#include "ball.hpp"
// With U=(4r-3)Y, the ODE is cubic and no rational potential remains.
// Coefficients in t=(r-c)/h. For n>N prove a geometric tail with ratio 1/3.
struct Jet { B u,d; };
Jet advance(B c,B h,B k,Jet init,bool bolt){
    B h2=h*h,h3=h*h2;
    B P[]={c*(c-1)*(4*c-3),h*(12*c*c-14*c+3),h2*(12*c-7),4*h3};
    B T[]={h*(3-2*c),0-2*h2,0,0};
    B Q[]={h2*(2-k*c*c*(4*c-3)),0-k*h3*(12*c*c-6*c),0-k*h2*h2*(12*c-3),0-4*k*h2*h3};
    int N=(bits==256?132:188),e=bolt?1:0;
    if(bolt)check(arb_is_zero(P[0].v)&&arb_equal(P[1].v,T[0].v),"indicial");
    B bound;
    auto get=[](B* p,int j)->B{return (j<0||j>3)?B(0):p[j];};
    int mult=1;
    for(int j=1;j<=5-e;j++){
        mult*=3;
        bound=bound+mult*(abs(get(P,j+e))+abs(get(T,j+e-1))/N+abs(get(Q,j+e-2))/(N*N));
    }
    check(bound<P[e],"tail test");
    vector<B> a(N+1);
    a[0]=init.u;a[1]=h*init.d;
    for(int n=2-e;n<=N;n++){
        B sum;
        for(int j=1;j<=min(n,5-e);j++){
            long m=n-j;
            sum=sum+(m*(m-1)*get(P,j+e)+m*get(T,j+e-1)+get(Q,j+e-2))*a[m];
        }
        a[n]=(0-sum)/(P[e]*n*(n-1+e));
    }
    B tail,u,d;
    for(int j=4;j>=0;j--)tail=tail/3+abs(a[N-j]);
    for(int i=N;i>=0;i--){u=u+a[i];d=d+i*a[i];}
    arb_add_error(u.v,(tail/2).v);
    arb_add_error(d.v,(tail*(2*N+3)/4).v);
    return {u,d/h};
}
Jet solution(B k,int end){
    Jet a{1,0};
    B c=1;
    int count=0;
    while(c<end){
        B h=1;
        if(!count)h=B(1)/64;
        else while(c-1<16*h)h=h/2;
        if(end<c+h)h=end-c;
        a=advance(c,h,k,a,!count);c=c+h;
        check(++count<300 && arb_is_exact(c.v),"mesh");
    }
    check(arb_equal_si(c.v,end),"end");
    B D=4*c-3;
    return {a.u/D,(D*a.d-4*a.u)/sq(D)};
}
B spectrum(){
    B a=B(76)/100,b=B(78)/100;
    int end=bits==256?44:49;
    // Find the Dirichlet zero using midpoint secants only to select test inputs.
    B s=mid(solution(a,end).u),t=mid(solution(b,end).u);
    for(int i=0;i<16;++i){
        B c=mid(b-t*(b-a)/(t-s));
        a=b;b=c;s=t;t=mid(solution(c,end).u);
        if(abs(t)<num("1e-22"))break;
    }
    B pad=num("1e-29"),lo=b-pad,hi=b+pad;
    check(B(3)/4<lo && hi<B(4)/5 && 6<lo*sq(B(end))*sq(B(4*end-3)),"exterior");
    Jet l=solution(lo,end),r=solution(hi,end);
    check(l.u<0 && l.d<0 && 0<r.u && 0<r.d,"shoot signs");
    emit("radius",end);emit("lo",lo);emit("hi",hi);
    emit("leftY",l.u);emit("leftD",l.d);emit("rightY",r.u);emit("rightD",r.d);
    B K=hull(lo,hi);emit("lambda_GM2",(0-K)/4);
    return K;
}
