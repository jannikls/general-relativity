"""Exact four-dimensional jet calculus. X=exp(A), C=exp(l), Z=exp(P).
No field equation is used in constructing the tensors. See curvature.txt for K.
"""
import sympy as sp
from itertools import product,combinations
from functools import lru_cache
if not __debug__: raise RuntimeError("Enable assertions")
s,X,C,Z,Q,f,mu=sp.symbols('s X C Z Q psi mu')
rules=[{s:1},{s:0}]
def jets(name,value,scale=1):
    t,x,tt,tx,xx=sp.symbols(' '.join(name+b for b in ('t','x','tt','tx','xx')))
    rules[0].update({value:scale*t,t:tt,x:tx})
    rules[1].update({value:scale*x,t:tx,x:xx})
    return t,x,tt,tx,xx
At,Ax,Att,Atx,Axx=jets('A',X,X)
lt,lx,ltt,ltx,lxx=jets('l',C,C)
Pt,Px,Ptt,Ptx,Pxx=jets('P',Z,Z)
Qt,Qx,Qtt,Qtx,Qxx=jets('Q',Q)
u,w,ftt,ftx,fxx=jets('f',f)
@lru_cache(None)
def diff(a,i):
    a=sp.sympify(a)
    if i>=2:return sp.S.Zero
    return sum((a.diff(k)*rules[i][k] for k in a.free_symbols if k in rules[i]),sp.S.Zero)
dt=lambda a:diff(a,0)
dx=lambda a:diff(a,1)
def eq(a,b=0):
    d=sp.cancel(a-b)
    assert d==0,sp.factor(d)
N=C*X
L=lambda v,z,vv,zz:vv+(1/s-lt)*v-C**2*(zz+lx*z)
ef=L(u,w,ftt,fxx)+N**2*mu**2*f
ep=L(Pt,Px,Ptt,Pxx)-Z**2*(Qt**2-C**2*Qx**2)
eqw=L(Qt,Qx,Qtt,Qxx)+2*(Pt*Qt-C**2*Px*Qx)
k=1/(4*s**2*N**2)
r=(C**2*(Axx+lxx+lx*(Ax+lx))-Att+lt*At)/N**2
B=s*(u**2+C**2*w**2+N**2*mu**2*f**2)/2
D=B-s*N**2*mu**2*f**2
J=s*u*w
W=(u**2/N**2-w**2/X**2-mu**2*f**2)/2
Tg=Pt**2+Z**2*Qt**2
Xg=Px**2+Z**2*Qx**2
gw=(Tg+C**2*Xg)/4
jw=(Pt*Px+Z**2*Qt*Qx)/2
I=range(4)
pairs=list(combinations(I,2))
def derive(mode,out):
    gow=mode=='Gowdy'
    print(mode,flush=True)
    m=sp.Matrix([[Z,Z*Q],[Z*Q,1/Z+Z*Q**2]]) if gow else sp.eye(2)
    g=sp.diag(-N**2,X**2,s*m)
    inv=g.inv()
    eq(g.det(),-(s*C*X**2)**2)
    @lru_cache(None)
    def gamma(i,j,b):
        return sp.cancel(sum(inv[i,d]*(diff(g[d,j],b)+diff(g[b,d],j)-diff(g[j,b],d)) for d in I)/2)
    @lru_cache(None)
    def curvature(a,b,c,d):
        return sp.cancel(diff(gamma(a,d,b),c)-diff(gamma(a,c,b),d)+sum(
            gamma(a,c,j)*gamma(j,d,b)-gamma(a,d,j)*gamma(j,c,b) for j in I))
    Ric=sp.Matrix(4,4,lambda i,j:sum(curvature(a,i,a,j) for a in I))
    G=(Ric-g*(inv*Ric).trace()/2).applyfunc(sp.cancel)
    df=sp.Matrix([diff(f,i) for i in I])
    T=df*df.T-g*((df.T*inv*df)[0]+mu**2*f**2)/2
    KG=sum(inv[i,j]*(diff(df[i],j)-sum(gamma(a,i,j)*df[a] for a in I))
           for i,j in product(I,repeat=2))-mu**2*f
    eq(KG,-ef/N**2)
    trace=r+k+lt/(2*s*N**2)
    orbit=trace*m
    energy=flux=0
    if gow:
        energy,flux=gw,jw
        orbit+=((Z*m.diff(Z)*ep+m.diff(Q)*eqw)/2-m*(Tg-C**2*Xg)/4)/N**2
        eq(sp.Matrix([[a[0,0],a[0,1],a[1,1]] for a in (m,Z*m.diff(Z),m.diff(Q))]).det()**2,4*Z**2)
    Ht=At+1/(4*s)
    ht=Ht+lt
    hx=Ax+lx
    target=sp.diag(sp.Matrix([[Ht/s-energy,hx/s-flux],[hx/s-flux,(ht/s-energy)/C**2]]),s*orbit)
    stress=sp.diag(sp.Matrix([[B/s,J/s],[J/s,D/(s*C**2)]]),s*W*m)
    for i,j in product(I,repeat=2):
        eq(G[i,j],target[i,j]);eq(T[i,j],stress[i,j])
    # Off-shell divergence under the connection actually constructed.
    for j in I:
        div=sum(inv[a,b]*(diff(T[b,j],a)-sum(gamma(d,a,b)*T[d,j]+gamma(d,a,j)*T[b,d] for d in I))
                for a,b in product(I,repeat=2))
        eq(div,KG*df[j])
    print("G, T, KG and divergence verified including off-diagonals")
    # Independent contractions on bivectors. Coordinate inverse minors versus
    # a triangular orthonormal frame. Each antisymmetric pair gives factor 2.
    R=sp.Matrix(6,6,lambda i,j:sp.cancel(sum(g[pairs[i][0],a]*curvature(a,pairs[i][1],*pairs[j]) for a in I)))
    assert R==R.T
    def minors(M):
        return sp.Matrix(6,6,lambda a,b:M.extract(pairs[a],pairs[b]).det())
    U=minors(inv)
    raised=(U*R*U).applyfunc(sp.cancel)
    K=4*sum(a*b for a,b in zip(R,raised))
    # Work in a rational frame, length squares (-1,1,sZ,s/Z).
    frame=sp.diag(1/N,1/X,sp.Matrix([[1,-Q],[0,1]]) if gow else sp.eye(2))
    E=minors(frame)
    lengths=(frame.T*g*frame).applyfunc(sp.cancel)
    assert lengths.is_diagonal()
    V=minors(lengths.inv())
    RR=(E.T*R*E).applyfunc(sp.factor)
    KF=4*sum(V[i,i]*V[j,j]*RR[i,j]**2 for i,j in product(range(6),repeat=2))
    eq(K,KF)
    print(mode,'bivectors',pairs,'frame lengths squared',lengths.diagonal(),file=out)
    print('K = 4 sum_ij R_ij^2/(length2[a]*length2[b]*length2[c]*length2[d]) for i=ab, j=cd. Symmetric upper entries:',file=out)
    for i,j in product(range(6),repeat=2):
        if i<=j and RR[i,j]!=0:print(pairs[i],pairs[j],RR[i,j],file=out)
    print('K =',KF,file=out,flush=True)
    print("K coordinate/frame match",flush=True)
    if not gow:
        a=k+(At+lt)/(2*s*N**2)
        b=At/(2*s*N**2)
        d=C*hx/(2*s*N**2)
        eq(K,4*(r**2+k**2+2*a**2+2*b**2-4*d**2))
        # General vector source, no single-field identity.
        rho,pr,j0,W0=sp.symbols('rho pr j W')
        onshell={At:s*N**2*rho-1/(4*s),lt:s*N**2*(pr-rho),Ax:s*N**2*j0/C-lx}
        eq(a.xreplace(onshell),(pr+k)/2);eq(b.xreplace(onshell),(rho-k)/2);eq(d.xreplace(onshell),j0/2)
        eq((W0-k-lt/(2*s*N**2)).xreplace(onshell),W0-k+(rho-pr)/2)
        conform={C:1,lt:0,lx:0,lxx:0}
        eq((G[0,0]-G[1,1]).xreplace(conform))
        eq((T[0,0]-T[1,1]).xreplace(conform),X**2*mu**2*f**2)
        eq(G[2,2].xreplace(conform),s*(-Att+Axx+1/(4*s**2))/X**2)
        eq(K.xreplace({At:-1/(4*s),Att:1/(4*s**2),Ax:0,Axx:0,**conform}),12*k.xreplace(conform)**2)
        print("plane source K, conformal obstruction and vacuum K verified")
    else:
        eq(K.xreplace({Z:1,Q:0,Pt:0,Px:0,Ptt:0,Pxx:0,Ptx:0,Qt:0,Qx:0,Qtt:0,Qxx:0,Qtx:0}),planeK)
        # Homogeneous vacuum geodesic at s=1, initial P'=0,Q'=a.
        a=sp.Symbol('a')
        eq(K.xreplace({s:1,X:1,Z:1,Q:0,C:1,Pt:0,Ptt:a*a,Qt:a,Qtt:-a,
            At:(a*a-1)/4,Att:(1-a*a)/4,lt:0,lx:0,lxx:0,Ax:0,Axx:0,
            Px:0,Qx:0,Ptx:0,Qtx:0,Pxx:0,Qxx:0}),(a*a-1)**2*(a*a+3)/4)
        print("zero-wave limit and vacuum counterfamily verified")
    return K

def evolution():
    # Keep C and X free. Test momentum propagation and trace equation
    # with and without both gravitational polarisations.
    for gw0,jw0,dif in ((0,0,0),(gw,jw,Tg-C**2*Xg)):
        b,d,j=B+s*gw0,D+s*gw0,J+s*jw0
        repl={ftt:ftt-ef,Ptt:Ptt-ep,Qtt:Qtt-eqw,At:b-1/(4*s),lt:D-B}
        repl={key:value.subs(lt,D-B) for key,value in repl.items()}
        eq((dx(d)-dt(j)-(D-B)*(Ax+lx-j)).xreplace(repl))
        eq((r+k+lt/(2*s*N**2)-dif/(4*N**2)-W).xreplace(
            {Att:dt(b)+1/(4*s**2),Axx:dx(j)-lxx}).xreplace(repl).subs(Ax,j-lx))
        eq((dt(C**-2)-2*B/C**2+2*D/C**2).xreplace(repl))
    eq((dx(s*gw)-dt(s*jw)).xreplace(repl).subs({C:1,mu:0,lt:0,lx:0}))
    eq((D-dt(s*f*u)/2-s*((C*w)**2-f*C*dx(C*w)-lt*f*u)/2).xreplace(repl))
    # homogeneous first jets
    q=3/(4*s)+s*u**2
    hom={Pt:0,Px:0,Qt:0,Qx:0,At:s*u**2-1/(4*s),lt:-s*u**2,w:0,f:-u/(mu*N),fxx:0,ftx:0}
    eq(dt(B).xreplace(repl).subs(hom,simultaneous=True),-s**2*u**4-u**2/4)
    eq(dt(W).xreplace(repl).subs(hom,simultaneous=True),u**2*(2*mu/N-q/N**2))
    print("momentum propagation, orbit trace, inverse ODE, massless wave flux, virial and jets verified")
if __name__=='__main__':
    print("SymPy",sp.__version__)
    with open('curvature.txt','w') as out:
        planeK=derive("plane",out)
        derive("Gowdy",out)
    evolution()
    print("PASS")
