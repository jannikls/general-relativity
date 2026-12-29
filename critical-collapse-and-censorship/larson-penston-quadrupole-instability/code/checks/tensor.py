"""Fresh 4D metric calculation, at a point in comoving coordinates.
All symbols are formal. No input numerical answers or files.
Use area radius as the unit at the evaluation point."""
import sympy as S
from functools import lru_cache as memo
def check(t,why):
    if S.expand(t)!=0:raise ValueError((why,S.expand(t)))
def derive():
    t,x,y,z=S.symbols('t x y z')
    coords=(t,x,y,z)
    origin=dict.fromkeys(coords,0)
    U,W,mu,nu,D,q,dm,dn=S.symbols('U W mu nu D q mu_x nu_t')
    g=1+q
    m=(1+U**2-W**2)/2
    # In diagonal comoving gauge choose A_t=B_x=0, with A_xx free at the point.
    # Free cross derivatives encode mu' and dot nu.
    lapse_xx=S.Symbol("A_xx")
    A=1+lapse_xx*x*x/2+nu*x+(dn+nu*mu)*t*x
    B=1+mu*t+(dm+nu*mu)*t*x+(lapse_xx+2*m-g*D/2)*t*t/2
    r=1+U*t+W*x+(nu*U+mu*W)*t*x+(nu*W-m-q*D/2)*t*t/2+(mu*U+m-D/2)*x*x/2
    Y,L1,L2,H1,H2=S.symbols('Y L1 L2 H1 H2')
    Yjet=Y+L1*y+L2*z+(H1-3*Y)*y*y/2+H2*y*z-(H1+3*Y)*z*z/2
    def field(name):
        a,b,c,d,e,f=S.symbols(' '.join(name+j for j in ('','t','x','tt','tx','xx')))
        return a+b*t+c*x+d*t*t/2+e*t*x+f*x*x/2,(a,b,c,d,e,f)
    k,(K,Kt,Kx,Ktt,Ktx,Kxx)=field('k')
    l,(C,Ct,Cx,Ctt,Ctx,Cxx)=field('c')
    p,(P,Pt,Px,Ptt,Ptx,Pxx)=field('p')
    phi=K+C
    # Separate 2-jets and multiply by the Leibniz rule.
    ij=range(4)
    @memo(None)
    def jet(u,i=-1,j=-1):
        if i==-1:return u.xreplace(origin) if hasattr(u,'xreplace') else S.Integer(u)
        if j==-1:return S.diff(u,coords[i]).xreplace(origin)
        return S.diff(u,coords[i],coords[j]).xreplace(origin)
    def mul(factors,i=-1,j=-1):
        if not factors:return S.Integer(0)
        if len(factors)==1:return jet(factors[0],i,j)
        a,b=factors[0],factors[1:]
        if i==-1:return jet(a)*mul(b)
        if j==-1:return jet(a,i)*mul(b)+jet(a)*mul(b,i)
        return jet(a,i,j)*mul(b)+jet(a,i)*mul(b,j)+jet(a,j)*mul(b,i)+jet(a)*mul(b,i,j)
    sphere={(2,2):1-z*z/3,(3,3):1-y*y/3,(2,3):y*z/3}
    metric={(0,0):(-A,A),(1,1):(B,B)}
    metric.update({key:(r,r,h) for key,h in sphere.items()})
    eta=S.Symbol('eta')
    h={(0,0):(A,A,k+l-2*eta,Yjet),(1,1):(B,B,k+l,Yjet),(0,1):(-A,B,p,Yjet)}
    h.update({key:metric[key]+(k,Yjet) for key in sphere})
    sign=[-1,1,1,1]
    @memo(None)
    def component(order,i,j,*derivs):
        return S.expand(mul((metric,h)[order].get((min(i,j),max(i,j)),()),*derivs))
    @memo(None)
    def G(o,i,j,k):
        return S.expand((component(o,i,j,k)+component(o,i,k,j)-component(o,j,k,i))/2)
    @memo(None)
    def inv1(i,j):return -sign[i]*sign[j]*component(1,i,j)
    @memo(None)
    def riem(o,i,j,k,w):
        def pair(a,b,c,d):
            value=sum(sign[f]*G(i1,f,a,b)*G(o-i1,f,c,d) for f in ij for i1 in range(o+1))
            if o:value+=sum(inv1(f,e)*G(0,f,a,b)*G(0,e,c,d) for f in ij for e in ij)
            return value
        term=(component(o,i,w,j,k)+component(o,j,k,i,w)-component(o,i,k,j,w)-component(o,j,w,i,k))/2
        return S.expand(term+pair(j,k,i,w)-pair(j,w,i,k))
    @memo(None)
    def ric(o,j,w):
        v=sum(sign[i]*riem(o,i,j,i,w) for i in ij)
        if o:v+=sum(inv1(i,k)*riem(0,i,j,k,w) for i in ij for k in ij)
        return S.expand(v)
    tr=sum(sign[i]*ric(0,i,i) for i in ij)
    for i in ij:
        for j in ij:check(ric(0,i,j)-component(0,i,j)*tr/2-(D if i==0 else D*q)*int(i==j),'background')
    check(ric(1,2,3)+eta*H2,'trace-free angular')
    dtr=S.expand(sum(sign[i]*ric(1,i,i) for i in ij)+sum(inv1(i,j)*ric(0,i,j) for i in ij for j in ij))
    om,ga,al=S.symbols("omega gamma alpha")
    du=[phi*Y/2,(ga-P/2)*Y,al*L1,al*L2]
    eq={}
    for i in ij:
        for j in range(i,4):
            stress=D*(g*(-int(i==0)*du[j]-int(j==0)*du[i])+q*component(1,i,j)+om*Y*int(i==j)*(1 if i==0 else q))
            eq[i,j]=S.expand((ric(1,i,j)-(tr*component(1,i,j)+dtr*component(0,i,j))/2-stress).subs(eta,0))
    # Solve projections from the Einstein tensor, then compare to evolution
    # in the physical sources used for shooting. r=1 throughout.
    rules={}
    def isolate(key,var,angular):
        expr=S.expand(eq[key].subs(rules,simultaneous=True)).coeff(angular)
        coef=expr.coeff(var)
        rules[var]=S.cancel(var-expr/coef)
    isolate((1,2),Pt,L1)
    check(rules[Pt]+Cx+2*nu*phi+2*mu*P,'transport')
    rules[Ptx]=S.expand(nu*rules[Pt]-2*((lapse_xx-nu**2)*phi+nu*(Kx+Cx)+dm*P+mu*Px)-Cxx)
    for key,v,ang in [((0,2),al,L1),((0,0),om,Y),((0,1),ga,Y),((1,1),Ktt,Y),((2,2),Ctt,Y)]:isolate(key,v,ang)
    ang=6+2*U*(2*mu+U)-D
    Sk=g*U*Ct+(4*U+q*(mu+2*U))*Kt-W*(1-q)*Cx-(nu+2*q*W)*Kx-(2*(1-W**2+q*D/2)-q*ang)*phi-2*g*C+2*(g*(nu+W)*U-(1-q)*mu*W)*P
    Sc=-2*(2*nu**2+D-6*m-2*U*(mu-U))*phi+4*C+3*mu*Ct+4*(mu-U)*Kt-(5*nu-2*W)*Cx-2*(2*mu*nu-2*(mu-U)*W+dm-dn)*P
    check(rules[Ktt]-q*Kxx+2*q*U*Px+Sk,'acoustic')
    check(rules[Ctt]-Cxx-2*(mu-U)*Px+Sc,'wave')
    check(S.cancel(D*rules[om])+Kxx-2*U*Px-ang*phi+2*C-2*(nu*U+(mu+U)*W)*P-U*Ct-(mu+2*U)*Kt-W*Cx+2*W*Kx,'density')
    check(S.cancel(2*g*D*rules[al])-Px-2*mu*phi-2*nu*P-Ct-2*Kt,'angular velocity')
    check(S.cancel(g*D*rules[ga])-(Ktx-nu*Kt)+W*Ct-U*Cx+(mu-2*U)*Kx
          -(8+2*U*(2*mu+U)-2*W*(2*nu+W)+(q-1)*D)*P/2,'radial velocity')
    for direction in [-1,1]:
        weights=[1,direction]
        cross=sum(weights[i]*weights[j]*riem(1,i,2,j,3) for i in [0,1] for j in [0,1])/2
        check(cross.subs(eta,0)+(phi-direction*P)*H2/2,'null shear')
    for key,expr in eq.items():check(S.cancel(expr.subs(rules,simultaneous=True)),key)
    print('PASS 4D comoving metric, all ten linearized Einstein equations, sound and wave sources, fluid reconstruction and null shear')
    return rules
if __name__=='__main__':derive()
