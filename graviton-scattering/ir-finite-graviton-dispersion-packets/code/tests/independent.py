"""Independent exact checks. No target code imported."""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from functools import cache
import re, sympy as sp
from decimal import Decimal, getcontext
getcontext().prec=40
D=10**170
def dec(x):
    return str(Decimal(x.numerator)/Decimal(x.denominator))
def floor(x):
    return Q((x*D)//1,D)
class I:
    # Rational interval with outward rounding. Only nonnegative roots used.
    def __init__(self,l,r=None):
        if r is None:r=l
        assert l<=r
        self.l,self.r=floor(Q(l)),-floor(-Q(r))
    def __add__(a,b):
        b=iv(b)
        return I(a.l+b.l,a.r+b.r)
    __radd__=__add__
    def __neg__(a):return I(-a.r,-a.l)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        b=iv(b)
        v=[x*y for x in (a.l,a.r) for y in (b.l,b.r)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=iv(b)
        assert b.l*b.r>0
        return a*I(1/b.r,1/b.l)
    def __rtruediv__(a,b):return iv(b)/a
    def __pow__(a,n):
        assert n>=0
        z=I(1)
        for _ in range(n):z=z*a
        return z
    def root(a,n):
        assert a.l>=0
        def lower(x):
            k=int(sp.integer_nthroot((x*D**n)//1,n)[0])
            assert k**n<=x*D**n<(k+1)**n
            return Q(k,D)
        l,r=lower(a.l),lower(a.r)
        return I(l,r if r**n==a.r else r+Q(1,D))
def iv(x):return x if isinstance(x,I) else I(x)

def readall():
    tables=[]
    for host in ('runA','runB','runC'):
        band=Path('evidence/band-'+host+'.tsv').read_text().splitlines()
        assert len(band)==14
        for offset,p in [(0,256),(7,512)]:
            out={}
            for prefix,num in [('',296),('gap-',7),('band-',5)]:
                lines=band[offset:offset+7] if prefix=='band-' else Path(f'evidence/{prefix}{host}-{p}.tsv').read_text().splitlines()
                assert len(lines)==num+2 and lines[-1]=='# PASS'
                ver='3.6.0' if host=='runA' else '3.0.1'
                assert lines[0]==f'# bits={p} flint={ver} threads=1'
                for row in lines[1:-1]:
                    name,v=row.split('\t')
                    assert name not in out
                    if v=='0':mid=rad=Q(0)
                    else:
                        m=re.fullmatch(r'\[([-+.e0-9]+) \+/- ([+.e0-9-]+)\]',v)
                        assert m, (name,v)
                        mid,rad=map(Q,m.groups())
                        assert 0<rad<max(1,abs(mid))*Q(1,10**40)
                    out[name]=(mid-rad,mid+rad)
            assert len(out)==308
            tables.append(out)
    assert all(t.keys()==tables[0].keys() for t in tables)
    bounds={k:(max(t[k][0] for t in tables),min(t[k][1] for t in tables)) for k in tables[0]}
    assert all(l<=r for l,r in bounds.values())
    return bounds

def angular_checks():
    # Differentiate numerator/denominator pairs, then homogenize x=u/(1+u), k=v/(4+4v).
    # In the resulting polynomial, entries are binomial multiples of Bernstein controls.
    x,k=sp.symbols('x k')
    den=sp.Poly(1-k*x*x,x,k)
    archive=Path('evidence/exact.log').read_text().splitlines()
    for block,(d,lam) in enumerate([(0,0),(0,1),(8,0),(8,1)]):
        p=sp.Poly((1-x)**4*(1-lam*k*x*x/2),x,k)
        for i in range(3):
            if i==2:p2=p
            p=p.diff(x)*den-(d+i)*p*den.diff(x)
        pol=(p2*den-p*sp.Poly(x,x,k)).exquo(sp.Poly(1-x,x,k))
        assert pol.degree(x)<=9 and pol.degree(k)<=4
        controls=[]
        for r in range(10):
            for t in range(5):
                c=sum(Q(intval)*comb(9-i,r-i)*comb(4-j,t-j)/4**j
                      for (i,j),intval in pol.terms() if i<=r and j<=t)/comb(9,r)/comb(4,t)
                assert c==Q(archive[12*block+2+r].split()[t+1])
                controls.append(c)
        print('Bernstein',d,lam,len(controls),min(controls))
        assert min(controls)>0 and min(controls)==Q(archive[12*block].split()[-1])
    # Explicit Jacobi binomial formula in z and 1-z, not hypergeometric coefficients.
    count=0
    equality=[]
    for y in map(Q,[1,'5/4',2,15,100,1000]):
        for H in (0,4):
            for J in range(H,81,1 if H else 2):
                v=kernel(J,H,y,h)
                rhs=A-C*(J*(J+1)-H*(H+1))/y
                assert v>0 and y*y*v>=rhs
                if y*y*v==rhs:equality.append((int(y),H,J))
                count+=1
    assert count==708 and equality==[(1,0,0),(1,4,4),(1,4,5)]
    print(count,'exact Jacobi comparisons, tight at',equality)
    # all plotted spins
    neg=[j for j in range(0,121,2) if kernel(j,0,Q(1),h)<kernel(j,0,Q(1),h/16)]
    print('negative even spins in cutoff figure',neg)
    assert 64 in neg
@cache
def jacobi(j,H):
    n=j-H
    # P_n^(0,2H)(1-2z)
    return [(-1)**l*sum(comb(n,i)*comb(n+2*H,i)*comb(n-i,l-i) for i in range(l+1)) for l in range(n+1)]
@cache
def m(j,h):
    return h**(2*j+2)*sum(Q((-1)**i*comb(4,i),2*j+2+i) for i in range(5))
def kernel(j,H,y,h):
    return sum(c*(2*y*m(i,h)-m(i+1,h))/(2*y**(i+1)) for i,c in enumerate(jacobi(j,H)))
h=Q(1,2)
a,b,c,f=[m(i,h) for i in range(4)]
A,C=a-b/2,b-c/2
assert b==18*c and 38*C>A>37*C and 38*f*8/(63*c)<Q(1,2)
assert (1-Q(1,256))**4>Q(1,2) and A-C-a/32>0 and C>f/2

def analytic_checks():
    s,q,K,w,g4,g5,g6,j4=sp.symbols("s q K w g4 g5 g6 j4",nonzero=True)
    t=q-s
    # w = |g3hat|^2
    F=K/(-q*s*t)-K*w*s*q/(4*t)+g4+g5*t+g6*t*t+j4*s*q
    Fc=F.subs(s,t)
    c2=(s-t)*(F+Fc)
    c3=Fc-F
    for expr,expected in [(c2,2*K/q+K*w*q**3/4),(c3,-K*w*q*q/4),
         (c2/(-s*t),2*g4+(K*w/2+g5)*q+(g6+j4)*q**2),
         (c3/(-s*t),g5+(g6-j4)*q)]:
        assert sp.cancel(expr+expr.subs(s,t))==0
        res=sp.residue(expr,s,0)
        assert sp.simplify(res-expected)==0
        print('energy residue',res)
    z4,z3=sp.symbols('z4 z3')
    hall=z3*s*t*(-q)+z4*(s*s+t*t+q*q)**2/2
    assert sp.residue((s-t)*hall/(-s*t)**3,s,0)==2*z4
    for num,coeff in [(s,s*s),(t,s*s),(-q,0)]:
        assert sp.cancel(sp.limit(q*num**4/(-q*s*t),q,0)-coeff)==0
    # string zeta term from log Gamma series, independent contact extraction
    u=-s-t
    assert sp.expand(s**3+t**3+u**3-3*s*t*u)==0
    assert sp.expand(s**4+t**4+u**4-(s*s+t*t+u*u)**2/2)==0
    e,x,p=sp.symbols('e x p',positive=True)
    assert sp.simplify(sp.limit(sp.integrate((1-x)**4/x,(x,p,p/e)),p,0)+sp.log(e))==0
    print('all-plus residue, Einstein helicities, string polynomials and packet log OK')
    # Continuum directly integrate both kernels and mass moments before solving.
    y,u,v,L=sp.symbols('y u v L',positive=True)
    e=sp.Rational(1,65536)
    W=lambda r:(1-p/r)**4
    def act(r,lam):
        return sp.integrate(p*W(r)*(1-lam*p*p/(2*y)),(p,0,r))
    mass=lambda expr:sp.integrate(1600*expr/y**5,(y,1,2))
    X=mass(u/y)
    B=mass(u+v)
    wide,narrow=mass((u+v)*y*y*act(h,1)),mass((u+v)*y*y*act(e*h,1))
    P=wide-narrow-L-X*sp.integrate(p**7*W(h),(p,0,h))*(1-e**8)/2
    P3=mass((u-v)*y*act(h,0))-X*sp.integrate(p**5*W(h),(p,0,h))
    sol,=sp.solve([P,P3],(u,v),dict=True)
    assert sp.expand(P.subs(sol))==sp.expand(P3.subs(sol))==0
    null=-4*mass(u/y**2)
    print('band u/L v/L',sol[u]/L,sol[v]/L)
    co=lambda expr:Q(sp.cancel(expr.subs(sol)/L))*16*log2
    ro,re0,X0,B0=map(co,(u/9,v/2,X,B))
    assert 0<ro.l<=ro.r<1 and 0<re0.l<=re0.r<1 and B0.l>800 and B0.l>X0.r>0
    assert co(null).r<0
    print('P=P3 residuals exactly zero; null polynomial integral in mu units',dec(co(null).l))
    print('S diagonal 1-2*cap fraction (4,0)',dec((1-2*ro).l),dec((1-2*re0).l))
    print('over-cap by rescaling equations',dec((2*re0).l),'P residual when doubled = L')
    return dict(rho0=re0,rho4=ro,X=X0,B=B0,alpha3=2*X0.root(2))


def em(which):
    # Euler-Maclaurin on original massless spin sums, with an explicit remainder.
    # c[n]=coefficient of s^n in f(N+s); rational division via multiplication.
    N=512
    if which=='z3':
        partial=sum(Q(1,j**3) for j in range(1,N))
        integral=Q(1,2*N*N)
        num=[1]
        den=[comb(3,i)*N**(3-i) for i in range(4)]
    else:
        start,step,offset=(2,2,0) if which==0 else (5,1,21)
        ff=lambda j:Q(step*(2*j+1),(j*j+j-offset)**4)
        partial=sum(ff(j) for j in range(start,N,step))
        d=N*N+N-offset
        integral=Q(1,3*d**3)
        num=[step*(2*N+1),2*step*step]
        s=sp.Symbol('s')
        den=[int(x) for x in reversed(sp.Poly((d+step*(2*N+1)*s+step**2*s*s)**4,s).all_coeffs())]
    coef=[]
    for i in range(128):
        p=num[i] if i<len(num) else 0
        coef.append((Q(p)-sum(den[j]*coef[i-j] for j in range(1,min(i+1,len(den)))))/den[0])
    terms=[-Q(sp.bernoulli(n))*coef[n-1]/n for n in range(2,129,2)]
    # Complete monotonicity => integral |f^(128)| = -f^(127)(0) on shifted tail.
    value=partial+integral+coef[0]/2+sum(terms)
    error=abs(terms[-1])
    assert 0<error<Q(1,10**145)
    print('EM',which,'remainder <=',dec(error))
    return I(value-error,value+error)
def hankel(r):
    # Angular cos series, truncate at odd k=199. Alternating bracket.
    def term(k):
        return Q((-1)**k*comb(2*k,k)*60**(2*k),factorial(2*k))*m(k,r)
    base=sum(term(k) for k in range(200))
    assert 60*r<201
    return I(base,base+term(200))
lo2=sum(Q(2,(2*j+1)*3**(2*j+1)) for j in range(210))
log2=I(lo2,lo2+Q(9,4*421*3**421))
g=Q(1,100)
V=16/g

def numbers():
    S0,S4,z=em(0),em(4),em('z3')
    S=S0+S4
    assert (S*6**5).l>9
    pi=16*atan(5)-4*atan(239)
    v=kernel(64,0,Q(1),h)
    n=kernel(64,0,Q(1),h/16)
    assert v-n==Q(re.search('J64 finite sign (.*)',Path('evidence/exact.log').read_text())[1])<0<v
    vals=dict(a=a,b=b,c=c,f=f,A=A,C=C,K64_wide=v,K64_narrow=n,K64_difference=v-n,
        H120_difference=hankel(h)-hankel(h/16),S_equal=S0,S_opposite=S4,S=S,typeII_B=2*z,
        heterotic_B=1+2*z,bosonic_sub_B=3+2*z,cap_Xmax=V*9/5,cap_alpha3=I(V*36/5).root(2),
        cap_M4_factor=I(Q(576,5)).root(10))
    assert vals['H120_difference'].r<0
    for i in range(101):
        x=Q(9*i,500)
        low=I(1-5*x/9).root(5)
        high=I(9-5*x).root(5)
        vals[f'cap{i}_lo']=9*V*(1-low**4)/4
        vals[f'cap{i}_hi']=V*(11+S.root(5)*high**4)/4
        assert vals[f'cap{i}_lo'].r < vals[f'cap{i}_hi'].l
        if i<100:
            t=S.root(5)/high
            assert t.l>Q(1,6)
            residual=vals[f'cap{i}_hi']/V-(Q(11,4)+t*(Q(9,5)-x)+S/(20*t**4))
            assert residual.l<=0<=residual.r
    vals['cap_Bmax']=vals['cap0_hi']
    print('Chiang et al. normalization, X=0 endpoint',dec((g*vals['cap_Bmax']/(4*pi)**2).l))
    for k in [8,12,16,20,24,32,48,64]:
        e=Q(1,2**k)
        L=log2*k
        d=(m(3,h)-m(3,h*e))/2
        eta=16/(g/(8*e))
        slope=A-C-a/32
        U=(L+eta)/(slope+C-d)
        top=(L+eta)/slope
        vals.update({'k%d_%s'%(k,s):v for s,v in dict(log=L,d=d,eta=eta,X=U,B=top,alpha3=(4*U).root(2),budget0_B=L/(A-C),budget0_X=L/(A-d)).items()})
        print('ceilings k',k,dec(eta),dec((4*U).root(2).r),dec(top.r))
        if k==16:
            vals['scale_factor']=(4*U).root(2).root(2).root(2)
            for i,extra in enumerate([0,1,3]):
                X=int(i==2)
                B=2*z+extra
                up=(L+eta-(C-d)*X)/slope
                dist=((1-(X/U).root(2))**2+(1-B/U)**2).root(2)
                vals.update({f'point{i}_vertical_ratio':B/up,f'point{i}_tip_distance':dist,f'point{i}_lower_slack':B-X})
    assert len(vals)==296
    vals.update(analytic_checks())
    return {k:iv(v) for k,v in vals.items()}
def atan(n):
    v=sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(150))
    return I(v,v+Q(1,301*n**301))

def edges(q,x,S):
    Y=q*q
    delta=Y**-5-5*x/9
    if delta<0:return None
    r=iv(delta).root(5)
    lower=(Y**-4-r**4)*9/4
    if delta==0:return lower,I(Q(1,2)+Q(9,4)*Y**-4)
    t=(S/(9*delta)).root(5)
    assert 6*t.l>=Y
    # Compare direct integrated fills and the optimized support function.
    upper=Q(1,2)+Q(9,4)*Y**-4+S/(4*t**4)
    dual=Q(1,2)+Q(9,4)*Y**-4+t*(Q(9,5)*Y**-5-x)+S/(20*t**4)
    assert max(dual.l,upper.l)<=min(dual.r,upper.r)
    return lower,upper
gaps=[(0,900),(0,1000),(1,2),(100,400),(900,1400),(1000,1200),(2500,3500)]
def validate(reference):
    bounds=readall()
    assert bounds.keys()==set(reference)|{f'X{i}_B{j}' for i,j in gaps}
    for key,v in reference.items():
        l,r=bounds[key]
        assert l<=v.l<=v.r<=r, (key,dec(v.l),dec(l),dec(r),dec(v.l-l),dec(r-v.r))
    for x,b0 in gaps:
        name=f'X{x}_B{b0}'
        l,r=bounds[name]
        lo,hi=edges(l,x/V,reference['S'])
        assert lo.r<=b0/V<=hi.l
        other=edges(r,x/V,reference['S'])
        if other is None:why='capacity'
        elif other[0].l>b0/V:why='lower'
        else:
            assert other[1].r<b0/V
            why='upper'
        print('gap',name,dec(r),'limiting edge',why)
    print('PASS 308/308 inside common printed enclosures of six tables (301 inclusions, 7 bracket proofs)')
if __name__=='__main__':
    angular_checks()
    values=numbers()
    validate(values)
    for k,v in values.items():
        print('reference',k,dec(v.l),'width<=',dec(v.r-v.l))

