#include "gp.hpp"
Z operator-(Z x){return Z(0)-x;}
// q analytic at the simultaneous zero. Divide T by r-r0 using primitives.
template<class X> X ratioQ(X r){return (17*r/6-1)/(9*(r-2)*(r-2)/4);}
void movableDisk(B R,B P,B D,B width){
    Z r0=Z(R)+disk(width), p0=Z(P)+disk(width);
    Z q0=p0*ratioQ(r0),h0=-(6+r0)*p0/6;
    Z v=(7*p0+(6+r0)*q0)/2;
    Z x=disk(D), r=r0+x;
    B rho=two(-9);
    Z q=q0+disk(rho),p=p0+x*q,h=h0+x*p;
    Z a=3+r/2,b=3-5*r/2,d=9*(r-2)*(r-2)/4;
    Z V=v+(3+r0/2)*disk(rho)+x*(2*q);
    Z S=2*h+b*p+d*q;
    Z f=5*(r+3)*(63+r*(27-r))/1728;
    Z g=5*r*(r+3)*(6-r)*(2*r+3)/1728;
    Z l=(21+r)/192,m=(756-r*(312+41*r))/1536;
    Z k=(r-6)*r*(13*r-18)/768;
    Z L=4*h-2*r*p,U=f*p-g*q;
    B dL=2*D*D+2*r.norm()*D,dU=f.norm()*D+g.norm();
    B dS=D*D+b.norm()*D+d.norm(),dV=(3+r0/2).norm()+2*D;
    B lip=(D*(l.norm()*D+m.norm()+dL*S.norm()+L.norm()*dS)
        +(1/V).norm()*(dU*S.norm()+U.norm()*(dS+(S/V).norm()*dV)))*(1/k).norm();
    // Bound the image of the constant function using S at the base exactly zero.
    B s0=D*(2*p.norm()+(3-5*r0/2).norm()*q0.norm()+B(5)/2*p.norm()
        +B(9)/4*(r+r0-4).norm()*q0.norm());
    B loss=(D*(l.norm()*p.norm()+m.norm()*q0.norm()+L.norm()*s0)+(U/V).norm()*s0)*(1/k).norm();
    require(lt(loss+rho*lip,rho)&&lt(q.norm()+h.norm()+p.norm(),10),"movable disk "+show(loss)+" "+show(lip));
}
State moving(B R,B P,B target,int n){
    B d=target-R,D=two(-21);
    require(lt(mag(d),D/8),"moving radius");
    B q0=ratioQ(R)*P,h0=-(6+R)*P/6;
    Coeff c(R,d);
    Poly h(n+1),p(h),q(h),V(h),U(h),S(h),L(h),W(h),G(h);
    h[0]=h0;p[0]=P;q[0]=q0;
    for(int j=0;j<=n;j++){
        auto row=[&](){
            V[j]=c.A[0]*q[j]/(j+1)+p[j]/2+3*p[j]/(j+1);
            U[j]=(dot(c.f,p,j)-dot(c.g,q,j)-dot(V,U,j,1))/V[0];
            if(j)S[j]=2*h[j]+dot(c.b,p,j)+dot(c.D,q,j);
            L[j]=4*h[j]-2*dot(c.r,p,j);
            G[j]=dot(c.l,p,j)+dot(c.m,q,j)-dot(L,S,j);
        };
        row();
        if(j){
            q[j]=(d*G[j-1]+dot(U,S,j)-dot(c.k,W,j,1))/(j*c.k[0]-U[0]*c.D[0]);
            W[j]=j*q[j];row();
        }
        if(j<n){h[j+1]=d*p[j]/(j+1);p[j+1]=d*q[j]/(j+1);}
    }
    // Bound S prime on the whole connecting interval, including the root.
    B Z=q[1]/d;
    for(int j=2;j<=n;j++)Z=err(Z,mag(j*q[j]/d));
    Z=err(Z,10*(n+2)*two(-3*n)*2/D);
    B y=span(R,target),v=err(P,sumabs(p,1)+10*two(-3*n)),w=err(q0,sumabs(q,1)+10*two(-3*n));
    B sp=-v/2+(2*y-6)*w+9*sqr(y-2)*Z/4;
    require(sp.pos()&&speed(y,{0,v,w}).pos(),"simple traces "+show(sp));
    B tail=10*two(-3*(n+1))*8/7;
    return {target,{err(eval(h),tail),err(eval(p),tail),err(eval(q),tail)}};
}
// A uniform holomorphic bidisk of endpoint data at each germ.
B diskWidth(){return two(-37);}
void fixedDisk(B H,B P,int c,B R){
    Z h=Z(H)+disk(diskWidth()),p=Z(P)+disk(diskWidth()),r=c==1?Z(0):Z(a());
    Field<Z> f(r,h,p,0,c);
    Z q=-f.N/f.Q;
    if(c==2){
        Z b=-9*(r-2)*(r-2)*5*r*(r+3)*(6-r)*(2*r+3)/(6912*f.T);
        Z delta=f.Q*f.Q-4*b*f.N;
        require(ball(acb_realref(delta.v)).pos(),"sheet");
        acb_sqrt(delta.v,delta.v,bits);
        q=(-f.Q-delta)/(2*b);
    }
    auto base=Field<Z>(r,h,p,q,c);
    Z lam=base.Q/base.k,z;
    if(c==2){
        // Derivative of B along (1,p,q,0), using rectangles for the elementary factors.
        Z T=base.T,S=base.S,t=(7*p+(6+r)*q)/2,s=-p/2+(2*r-6)*q;
        Z l=(21+r)/192,m=(756-r*(312+41*r))/1536;
        Z f=5*(r+3)*(63+r*(27-r))/1728,g=5*r*(r+3)*(6-r)*(2*r+3)/1728;
        Z fp=5*((63+r*(27-r))+(r+3)*(27-2*r))/1728;
        Z gp=g*(1/r+1/(r+3)-1/(6-r)+2/(2*r+3));
        Z U=f*p-g*q,A=4*h-2*r*p-U/T;
        Z Ap=2*p-2*r*q-(fp*p+f*q-gp*q-U*t/T)/T;
        z=(p/192+l*q-(312+82*r)*q/1536-s*A-S*Ap)/(base.k*(1-lam));
    }
    B rho=two(c==1?-11:-9);
    auto test=[&](B D,B u){
        Z y=disk(D);
        return local(r+y,h+y*(p+y*(q/2+y*z/6))+disk(u*D*D/2),
                     p+y*(q+y*z/2)+disk(D*u),q+y*z+disk(u),c==2);
    };
    Local t=test(R,rho),b=test(c==2?R*64:R,0);
    B lip=(t.Gq-lam).norm()+R*t.Gp.norm()+R*R*t.Gh.norm()/2;
    B loss=b.G.norm()/(c==2?64*63:1);
    require(lt(loss+rho*lip,((c==1?1:2)-ball(acb_realref(lam.v)))*rho)
        &&lt(h.norm()+p.norm()+q.norm()+R*z.norm()+rho,5),"complex germ "+show(loss)+" "+show(lip));
}
