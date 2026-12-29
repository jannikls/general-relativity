"""Linearize the four-dimensional Bondi metric in outgoing areal coordinates."""
import sympy as S
from functools import cache
from itertools import product
__author__='Jannik Schilling'
u,r,z,az,L=S.symbols('u r z az L')
X=u,r,z,az
I=range(4)
g,f,H,F,V,C,a,p,b,q= [S.Function(i)(u,r) for i in 'g f H F V C a p b q'.split()]
Y,Z=S.symbols('Y Z')
d=1-z*z
def D(v,i):
    if i!=2:return v.diff(X[i])
    return v.diff(z)+Z*v.diff(Y)+(2*z*Z-L*Y)/d*v.diff(Z)
T=z*Z-L*Y/2
G=S.Matrix([[-g*f,-g,0,0],[-g,0,0,0],[0,0,r*r/d,0],[0,0,0,r*r*d]])
h=S.Matrix([[-g*f*(H+F)*Y,-g*H*Y,r*V*Z,0],[-g*H*Y,0,0,0],[r*V*Z,0,r*r*T*C/d,0],[0,0,0,-r*r*d*T*C]])
A=G.inv()
B=-A*h*A
@cache
def chr1(m,i,j,k):
    M=(G,h)[m]
    return (D(M[i,k],j)+D(M[i,j],k)-D(M[j,k],i))/2
@cache
def gamma(m,i,j,k):
    return S.cancel(sum((A,B)[n][i,l]*chr1(m-n,l,j,k) for n in range(m+1) for l in I))
@cache
def R(m,i,j,k,l):
    return D(gamma(m,i,l,j),k)-D(gamma(m,i,k,j),l)+sum(
        gamma(n,i,k,w)*gamma(m-n,w,l,j)-gamma(n,i,l,w)*gamma(m-n,w,k,j) for n in range(m+1) for w in I)
@cache
def ric(i,j):
    return (sum(R(1,k,i,k,j) for k in I)-2*sum(
        D(v,i)*D(w*Y,j)+D(w*Y,i)*D(v,j) for v,w in [(a,p),(b,q)]))
def wave(v,w):
    return S.factor(sum((A,B)[m][i,j]*(D(D((v,w*Y)[1-m],i),j)-sum(
        gamma(n,k,i,j)*D((v,w*Y)[1-m-n],k) for n in range(2-m) for k in I))
        for i,j,m in product(I,I,range(2))))
def check(expr,name):
    if S.cancel(expr)!=0:raise ValueError(name)
def identities():
    dr=lambda v:r*v.diff(r)
    A0=g/f
    U=(dr(V)-V)/g
    scalar=dr(a)*p+dr(b)*q
    hrow=dr(H)-2*(dr(a)*dr(p)+dr(b)*dr(q))
    urow=dr(U)+2*U+(L-2)*dr(C)/2+dr(H)-2*H+4*scalar
    frow=dr(F)+A0*(F-(1+L/2)*H-L*(L-2)*C/4-L*(U+4*V/g)/2)
    crow=dr(dr(C))+A0*dr(C)-2*r/f*(dr(C)+C).diff(u)+2*A0*(U+2*V/g+H)
    def box(w):return dr(dr(w))+A0*dr(w)-2*r/f*(dr(w)+w).diff(u)
    def on(v):return v.subs(f.diff(r),(g-f)/r)
    check(r*r*ric(1,1)/(2*Y)-hrow,'rr')
    check(-2*r*ric(1,2)/Z-urow,'rA')
    check(on(-A0*(d*ric(2,2)+ric(3,3)/d)/(2*Y)-frow),'trace')
    check(on(-A0*(d*ric(2,2)-ric(3,3)/d)/T-crow),'shear')
    for w,t in ((a,p),(b,q)):
        rhs=box(t)-L*A0*(t+V/g*dr(w))+dr(F)*dr(w)+F*(dr(dr(w))+A0*dr(w))-H*box(w)
        check(on(r*r*g/f*wave(w,t)/Y-rhs),'KG')
    # Substitute a separated jet at y=2r/(-uf)=1.
    s0,w0,A1,y=S.symbols('s omega A y')
    D2=S.Matrix(S.symbols('cc pp qq'))
    D1=S.Matrix(S.symbols('c1 p1 q1'))
    D0=S.Matrix(S.symbols('c0 p0 q0'))
    M=S.eye(3)*s0+S.Matrix([[0,0,0],[0,0,w0],[0,-w0,0]])
    source=S.Matrix(S.symbols('i j k'))
    op=D2+A1*D1-y*(D2+D1+M*(D1+D0))+source
    pivot=op.subs(y,1).jacobian(D1)
    check(pivot.det()-(A1-1-s0)*((A1-1-s0)**2+w0**2),'pivot')
    sol=pivot.inv()*(M*D0-source)
    for value in op.subs(y,1).subs(dict(zip(D1,sol))):check(value,'cone')
    print('SymPy Bondi hierarchy, two wave rows and exact cone cancellation PASS',flush=True)
def extreme(e):
    # l=dr/sqrt(2 A), n=sqrt(2/A)/f (du-f dr/2)
    A0=g/f
    ray=[0,1] if e==0 else [1,-f/2]
    scale=1/(2*A0) if e==0 else 2/(A0*f*f)
    def term(i,j,k):
        down=sum(G[i,l]*R(1,l,k,j,k)+h[i,l]*R(0,l,k,j,k) for l in I)
        return down-h[k,k]*(D(a,i)*D(a,j)+D(b,i)*D(b,j))
    return -scale*sum(ray[i]*ray[j]*(d*term(i,j,2)-term(i,j,3)/d)
                      for i,j in product(range(2),repeat=2))/(2*r*r)
def invariants():
    # General polar harmonic coefficients in the trace-free angular convention.
    base=range(2)
    def cov(P,i,j):
        return D(P[j],i)-sum(gamma(0,k,i,j)*P[k] for k in base)
    def gs(hab,ha,K,G0,t):
        P=[ha[i]-r**2*D(G0,i)/2 for i in base]
        raised=A[:2,:2]*S.Matrix(P)
        return ([hab[i,j]-cov(P,i,j)-cov(P,j,i) for i in base for j in base]+
                [K+L*G0/2-2*raised[1]/r]+
                [v-sum(raised[i]*D(phi,i) for i in base) for phi,v in zip((a,b),t)])
    # Apply gs to the general gauge increment +Lie_xi, covariant base generator.
    xi=[S.Function(name)(u,r) for name in ('xu','xr')]
    angular=S.Function('eta')(u,r)
    baseLie=S.Matrix(2,2,lambda i,j:cov(xi,i,j)+cov(xi,j,i))
    mixed=[xi[i]+r**2*D(angular,i) for i in base]
    vec=A[:2,:2]*S.Matrix(xi)
    matter=[sum(vec[i]*D(v,i) for i in base) for v in (a,b)]
    for val in gs(baseLie,mixed,2*vec[1]/r-L*angular,2*angular,matter):
        check(val,'Gerlach-Sengupta')
    values=gs(h[:2,:2]/Y,[r*V,0],0,C,[p,q])
    kab=S.Matrix(2,2,values[:4])
    # Null-null invariant formula, independently of the direct Riemann evaluation.
    rays=[(S.Matrix([0,1]),f/(2*g)),(S.Matrix([1,-f/2]),2/(g*f))]
    out=[T*scale*(v.T*kab*v)[0]/(2*r*r) for v,scale in rays]
    # The physical radial derivative at fixed t is dr|u - du|r/f.
    out.append(r*(D(values[5],1)-D(values[5],0)/f))
    return out
def raw():
    trace=sum(ric(i,j)*A[i,j] for i,j in product(I,repeat=2))
    E=[ric(i,j)-G[i,j]*trace/2 for i in I for j in range(i,4)]
    # Scalar Jacobian test. Three scalars restricted to a spherical background
    # depend on just two coordinates. A pure gauge gives zero determinant.
    chi=sum(A[i,j]*D(a,i)*D(a,j) for i,j in product(I,repeat=2))
    delta=sum(B[i,j]*D(a,i)*D(a,j)+2*A[i,j]*D(a,i)*D(p*Y,j)
              for i,j in product(I,repeat=2))
    invariant=(
        (a.diff(u)*b.diff(r)-a.diff(r)*b.diff(u))*delta
        +(b.diff(u)*D(chi,1)-b.diff(r)*D(chi,0))*p*Y
        +(D(chi,0)*a.diff(r)-D(chi,1)*a.diff(u))*q*Y)
    return E+[wave(a,p),wave(b,q),extreme(0),extreme(4),invariant]+invariants()
from flint import acb,arb,acb_series,ctx
from pathlib import Path
def evaluate(exprs,subs):
    # Preserve exact rational constants including those in the angular jets.
    @cache
    def val(e):
        if e in subs:return subs[e]
        if e.is_Rational:return acb(int(e.p))/int(e.q)
        if e.is_Add:return sum(map(val,e.args))
        if e.is_Mul:
            t=acb(1)
            for v in e.args:t*=val(v)
            return t
        if e.is_Pow and e.exp.is_Integer:return val(e.base)**int(e.exp)
        raise ValueError(e)
    return list(map(val,exprs))
def read(line,ell):
    it=iter(line.split())
    def scalar():return arb(next(it).replace('_',' '))
    def pair():return acb(scalar(),scalar())
    if not ell:return pair()
    j=int(next(it));step=pair()
    def series(v):return acb_series([c/step**k for k,c in enumerate(v)])
    bg=[series([pair() for k in range(3)]) for i in range(6)]
    basis=[[pair() for i in range(8 if ell==1 else 10)] for k in range(3)]
    y=[series(row) for row in zip(*basis)]
    return j,bg,y
def substitute(j,bg,mode,s,w,ell,time):
    x=acb_series([acb(j)/4096,1])
    mass,lapse,v1,v2,h1,h2=bg
    # Rescale outgoing time by a constant so f=1 at the sample.
    speed=(x+lapse)*(-(1/(x+lapse)).integral()).exp()/(x[0]+lapse[0])
    unit=mass*speed
    scalar=[((x-lapse)*v2-(x+lapse)*h2)/(2*w),((x+lapse)*h1-(x-lapse)*v1)/(2*w)]
    subs={r:x[0]*time,L:acb(ell*(ell+1)),z:acb(1)/3}
    poly=S.legendre(ell,z)
    for sym,expr in ((Y,poly),(Z,poly.diff(z))):subs[sym]=evaluate([expr],subs)[0]
    def fields(names,values,weight):
        def derivative(vs,s0,i):
            dv=[x*v.derivative()+s0*v for v in vs]
            if len(vs)==2:
                dv[0]+=w*vs[1];dv[1]-=w*vs[0]
            if i==0:return [speed*t/lapse for t in dv]
            return [v.derivative()+t/lapse for v,t in zip(vs,dv)]
        for idx in [(),(0,),(1,),(0,0),(0,1),(1,1)]:
            cur=values
            for k,i in enumerate(idx):cur=derivative(cur,weight+k,i)
            vec=[v[0]*acb(time)**(-weight-len(idx)) for v in cur]
            if len(vec)==2:
                angle=w*acb(time).log()
                vec=[angle.cos()*vec[0]-angle.sin()*vec[1],angle.sin()*vec[0]+angle.cos()*vec[1]]
            for sym,val in zip(names,vec):
                subs[sym.diff(*(X[i] for i in idx)) if idx else sym]=val
    fields([g],[unit],acb(0));fields([f],[speed],acb(0))
    fields([a,b],scalar,acb(0));fields([p,q],mode[4:6],s)
    for name,value in [(H,mode[0]),(V,unit*mode[2]),(F,mode[3]),(C,mode[8] if ell>1 else acb_series([0,0,0]))]:
        fields([name],[value],s)
    return subs
def test(exprs,ell):
    lines=Path('.build/jet'+str(ell)).read_text().splitlines()
    s=read(lines[0],0)
    w=acb(arb(Path('background_root.txt').read_text().split()[0],arb('1.02e-93')))
    records={}
    worst=[arb(0)]*12
    for line in lines[1:]:
        j,bg,y=read(line,ell)
        if j in records:continue
        for time in (1,2):
            subs=substitute(j,bg,y,s,w,ell,time)
            result=evaluate(exprs,subs)
            err=max(e.abs_upper() for e in result[:12])
            if not all(e.contains(0) for e in result[:12]) or not err<arb('1e-32'):
                raise ArithmeticError(ell,j,time,result)
            worst=[max(t,v.abs_upper()) for t,v in zip(worst,result)]
            if ell>1:
                for v0,v1 in zip(result[12:14],result[15:17]):
                    if not (v0-v1).contains(0) or not abs(v0-v1)<arb('1e-32'):
                        raise ArithmeticError('GS curvature',j,v0,v1)
                if not result[17].is_finite():raise ArithmeticError('GS radial scalar')
            if ell==1 and j==4096 and time==1:
                if not abs(result[14])>arb('1e-10'):raise ValueError('scalar Jacobian',result[14])
                print('Dipole scalar Jacobian modulus > 1e-10 at cone')
            if time==1:
                lo,hi=map(abs,result[12:14])
                if ell>1 and not (lo>arb('1e-12') and hi>arb('1e-12')):raise ArithmeticError(j,lo,hi)
                records[j]=(lo,hi)
    if not {64,3840,4096}.issubset(records) or (ell==2 and 6144 not in records):
        raise ValueError('missing radii')
    if ell>1:print('GS gauge increments cancel, both Weyl contractions agree, E p1 reconstructed')
    print('ell',ell,'raw 10+2 residuals contain zero, modulus < 1e-32 at',2*len(records),'events')
    def bound(t):
        if t==0:return '0'
        return next('1e-'+str(k) for k in range(80,31,-1) if t<arb('1e-'+str(k)))
    print('uu ur uz uphi rr rz rphi zz zphi phiphi KG1 KG2', ' '.join(map(bound,worst)),flush=True)
    if ell==2:
        with open('weyl.tsv','w') as stream:
            print('x\tPsi0_floor_1e-10\tPsi4_floor_1e-10',file=stream)
            for j,(aa,bb) in sorted(records.items()):
                def floor(v):
                    k=int((v.lower()*10**10).floor().unique_fmpz())
                    if not k>0 or not v>arb(k)/10**10 or not v<arb(k+1)/10**10:raise ValueError(v)
                    return k
                print(j/4096,floor(aa),floor(bb),sep='\t',file=stream)
        print('Both extreme Weyl projections strictly positive in modulus. See weyl.tsv')
if __name__=='__main__':
    import sys
    ctx.dps=105;ctx.cap=3
    identities()
    exprs=raw()
    for ell in list(map(int,sys.argv[1:])) or [2,1,3]:test(exprs,ell)
