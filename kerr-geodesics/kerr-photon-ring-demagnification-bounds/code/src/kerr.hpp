#pragma once
#include "balls.hpp"
B Y(B r,B b){return r*sq(r-1)/(((r-1)^3)+1-b);}
B gamY(B y){
    B q=3*y/2-1,v=root((4*sq(q)-1)/3),V=(q+v)/2;
    return 2*ell('K',(q-v)/(2*V))/root(V);
}
B polarB(B r){return sq(r)*(3-r)/(r+1);}
B sizeD(B r){return 8*(r^3)/(27*(sq(r)-1));}
struct Kerr{
    B a,b,p,z;
    Kerr(B spin,B sini):a(spin),b(sq(a)),p(a*sini),z(b-sq(p)){}
    B J(B r)const{return r*(sq(r)-z);}
    B N(B r)const{return sq(r)*(r-3)+z*(r+1);}
    B normal(B r,B u)const{return N(r)-2*p*u*root(J(r));}
    B slope(B r)const{return (r-1)*(3*(r^4)-6*sq(r)*z-sq(z))/(4*J(r)*root(J(r)));}
    B radius(B u)const{
        if(arb_is_zero(a.a))return 3;
        // A floating estimate only seeds Newton. Inclusion uses two strict signs.
        double l=1+sqrt(1-b.mid()),h=4,zz=z.mid(),w=p.mid()*u.mid();
        for(int i=0;i<53;i++){
            double r=(l+h)*.5;
            if(r*r*(r-3)+zz*(r+1)<2*w*sqrt(r*(r*r-zz)))l=r;else h=r;
        }
        B r;arb_set_d(r.a,h);
        for(int i=0;i<(prec==256?3:4);i++){
            B v=normal(r,u)/(3*sq(r)-6*r+z-p*u*(3*sq(r)-z)/root(J(r)));
            r=r-v; arb_get_mid_arb(r.a,r.a);
        }
        B e=pow2(32-prec);
        check(pos(r-e-1-root(1-b))&&neg(normal(r-e,u))&&pos(normal(r+e,u)),"normal bracket");
        return hull(r-e,r+e);
    }
    B center(B r)const{return p*(r+1)/(r-1);}
    B support(B r,B u)const{return 2*root(J(r))/(r-1)+center(r)*u;}
    B width(B u)const{return support(radius(u),u)+support(radius(-u),-u);}
    void point(string key,B u)const{
        B r=radius(u),x=r-1,F=Y(r,b),g=gamY(F),tau,delta;
        out(key+"/r",r);out(key+"/h",support(r,u));out(key+"/gamma",g);
        out(key+"/exp",expo(-g));
        if(arb_is_zero(a.a)){tau=3*root(3)*pi();delta=pi();}
        else{
            B L=-(sq(r)*(r-3)+b*(r+1))/(a*x);
            B P=(r^3)*(4*b-r*sq(r-3))/sq(x);
            B S=2*r*(2*b+(r^3)-3*r)/sq(x),A=(S+root(sq(S)+4*P))/2;
            B T=A-S,m=-T/A,K=ell('K',m),E=ell('E',m),G=2*K/root(A);
            B k2=4*r*((x^3)+1-b)/sq(x);
            check(arb_overlaps(g.a,(root(k2)*G).a),"Kerr reduction");
            tau=sq(r)*(r+3)/x*G+2*root(A)*(E-K);
            delta=a*(r+1)/x*G;
            if(arb_is_zero(p.a)) delta=delta+pi();
            else{
                check(pos(L)||neg(L),"pole branch");
                B n=T/b;check(pos(1-n),"third kind domain");
                delta=delta+2*L*ell('P',m,n)/root(A)+(neg(L)?2*pi():B(0));
            }
        }
        out(key+"/tau",tau);out(key+"/delta",delta);
    }
};
struct Fit {
    const Kerr& k;
    B d0,d1,c,A,Beta,low,high,tol;
    int cells=0;
    explicit Fit(const Kerr& geom):k(geom){
        d0=k.width(0);d1=k.width(1);B dm=k.width(root(B(1)/2));
        c=(sq(d0)+sq(d1)-2*sq(dm))/(2*(d0+d1-2*dm));if (!pos(d1-c)) c=d1-(d0-d1)/1000;A=sq(d0-c);Beta=A-sq(d1-c);
        check(pos(c)&&pos(d1-c)&&pos(Beta),"circlipse "+c.str()+" "+d0.str()+" "+d1.str()+" "+dm.str());
    }
    struct Node{B u,r,s,f;};
    Node node(B u){
        B r=k.radius(u),s=k.radius(-u);
        B f=(k.support(r,u)+k.support(s,-u)-c-root(A-Beta*sq(u)))/d0;
        low=big(low,lower(magB(f)));
        return {u,r,s,f};
    }
    B h2(B r){return -2*sq(k.p)/(sq(r-1)*k.slope(r));}
    void bound(const Node&l,const Node&h,int depth){
        check(depth<36,"residual depth");
        B u=hull(l.u,h.u),d=A-Beta*sq(u);
        B f2=(h2(hull(l.r,h.r))+h2(hull(l.s,h.s))+Beta*A/(d*root(d)))/d0;
        B peak=upper(big(magB(l.f),magB(h.f))+magB(f2)*sq(h.u-l.u)/8);
        if(arb_is_finite(peak.a)&&pos(low+tol-peak)){
            high=big(high,peak);cells++;return;
        }
        Node mid=node((l.u+h.u)/2);
        bound(l,mid,depth+1);bound(mid,h,depth+1);
    }
    void run(string key,bool mesh=false){
        vector<Node> nodes;
        for(int i=0;i<=32;i++)nodes.push_back(node(B(i)/32));
        tol=mesh?big(B("1e-8"),low/25):big(B("2e-12"),low/25);
        for(int i=0;i<32;i++)bound(nodes[i],nodes[i+1],0);
        if(mesh)return;
        out(key+"/fitC",c);out(key+"/fitX",d1-c);out(key+"/fitY",d0-c);
        // Quantize only the enclosure endpoints, always outwards.
        B Q=pow2(16-ilogb(high.mid())),lo=lower(low*Q),hi=upper(high*Q);
        arf_floor(arb_midref(lo.a),arb_midref(lo.a));arf_ceil(arb_midref(hi.a),arb_midref(hi.a));
        check(pos(low-lo/Q)&&pos(hi/Q-high),"residual rounding");
        out(key+"/resLo",lo/Q);out(key+"/resHi",hi/Q);out(key+"/cells",cells);
    }
};
void runKerr(int spin,int angle){
    string key="sky/"+to_string(spin)+"/"+to_string(angle);
    B a=B(spin)/10000,s=angle==90?B(1):sine(pi()*angle/180);
    Kerr k(a,s);
    B dv=k.width(0),dh=k.width(1);
    out(key+"/vertical",dv);out(key+"/horizontal",dh);
    if(spin&&angle){check(pos(dv-dh),"anisotropy");out(key+"/asym",1-dh/dv);Fit(k).run(key);}
    else {out(key+"/asym",0);out(key+"/resLo",0);out(key+"/resHi",0);}
    for(int j=0;j<=36;j++){
        B u=j==18?B(0):cosine(pi()*j/36);
        k.point(key+"/"+to_string(j*5),u);
        out(key+"/"+to_string(j*5)+"/d",k.width(u));
    }
}
void extremum(){
    B a=B(9999)/10000,b=sq(a),e=1-b,x=solve(0,2,[&](B t){return (t^3)-e*(3*t+2);});
    B g=gamY(Y(1+x,b)),r=Kerr(a,0).radius(0);
    out("bound/r",1+x);out("bound/gamma",g);out("bound/max",pi());out("bound/polarR",r);
    out("bound/polarGamma",gamY(Y(r,b)));out("bound/polarD",sizeD(r));
    check(pos(4*b-(1+x)*sq(x-2))&&pos(pi()-g),"interior");
    B edge=Kerr(a,1).radius(-1);
    check(arb_overlaps(gamY(Y(edge,b)).a,pi().a),"edge");
}
void continuum(int angle,int n,string ceiling){
    // Linear interpolation of all three circlipse coefficients between spin knots.
    B amax=B(9999)/10000,s=sine(pi()*angle/180),c2=1-sq(s);
    B L=angle==17?B("1.89"):B("1.49"),x=L-1,z=sq(amax)*c2,w=z/sq(L);
    Kerr last(amax,s);
    check(neg(last.normal(L,-1))&&pos(1-2*w),"visible lower radius");
    B J=L*(sq(L)-z),sp=x*(3-6*w-sq(w))/(4*root(L));
    check(pos(sp),"normal derivative");
    B T=2*L*c2/(x*root(J)*(1-w));
    B U=2*s/x+2*amax*c2/(x*root(J))+3*amax*c2/(root(L*L*L)*(1-w)*root(1-w));
    B H=T+sq(U)/(2*sp),prevX,prevY,prevE,peak;
    for(int j=1;j<=n;j++){
        Kerr k(amax*j/n,s);Fit f(k);f.run("",true);
        B X=f.d1-f.c,Y=f.d0-f.c,E=f.d0*f.high;
        if(j==1){prevX=X;prevY=X;prevE=0;}
        B m=-big(-X,-prevX);
        B bnd=(big(E,prevE)+2*H*sq(amax/n)/8+big(sq(X-prevX),sq(Y-prevY))/(8*m))/9;
        check(pos(m)&&pos(B(ceiling)-bnd),"continuum ceiling "+bnd.str()+" angle "+to_string(angle));
        peak=big(peak,bnd);
        prevX=X;prevY=Y;prevE=E;
    }
    out("continuum/"+to_string(angle)+"/H",H);
    out("continuum/"+to_string(angle)+"/N",n);
    out("continuum/"+to_string(angle)+"/bound",B(ceiling));
    cerr<<"continuous spin checked "<<angle<<" peak bound "<<peak.mid()<<endl;
}
