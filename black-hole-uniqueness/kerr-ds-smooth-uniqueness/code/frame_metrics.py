import sys
if sys.flags.optimize:
    raise SystemExit("Unoptimized Python required")
"""Fresh metric-to-wave test.  Python 3 + mpmath.
Usage: python3 -B frame_metrics.py [dps] [short]
The base coordinates occupy slots 1 and 2, the Killing coordinates 0 and 3.
All quantities in the calculation come from input metrics.  Model expressions
for the PD family are used solely on the check side of comparisons.
"""
from itertools import product, combinations
import sys
import mpmath as mp
mp.mp.dps = int(sys.argv[1]) if len(sys.argv)>1 else 140
R = mp.mpf
I = mp.j
D = range(4)
P = list(combinations(D, 2))
eps = (-1,1,1,1)
cyclic = [(1,2,3),(2,3,1),(3,1,2)]
O = (0,3)
# Taylor coefficients indexed by exponents, no factorial in reconstruction.
deg = 4
powers = [(i, s-i) for s in range(deg+1) for i in range(s+1)]
idx = dict(zip(powers, range(len(powers))))
routes = [[(idx[k,l], idx[i-k,j-l]) for k in range(i+1) for l in range(j+1)]
          for i,j in powers]
empty = [R(0)]*len(powers)

class T:
    __slots__ = ('a',)
    def __init__(self,val):
        if isinstance(val,list): self.a=val
        else:
            self.a=empty.copy()
            self.a[0]=val if not isinstance(val,int) else R(val)
    @property
    def c(self): return self.a[0]
    def __neg__(self): return T([-q for q in self.a])
    def __add__(self,b):
        if isinstance(b,T): return T([x+y for x,y in zip(self.a,b.a)])
        a=self.a.copy()
        a[0]+=b
        return T(a)
    __radd__=__add__
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return (-self)+b
    def __mul__(self,b):
        if isinstance(b,T):
            x,y=self.a,b.a
            return T([sum((x[k]*y[l] for k,l in route if x[k] and y[l]), R(0))
                      for route in routes])
        return T([x*b for x in self.a])
    __rmul__=__mul__
    def __pow__(self,p):
        if isinstance(p,int) and p>=0:
            if not p: return T(1)
            if p==1: return self
            u=self**(p//2)
            return u*u if p%2==0 else u*u*self
        v=self*(1/self.c)-1
        v.a[0]=R(0)
        z=T(1)
        for k in range(deg,0,-1):
            z=1+z*v*((p-k+1)*R(1)/k)
        return z*(self.c**p)
    def __truediv__(self,b): return self*(b**-1 if isinstance(b,T) else R(1)/b)
    def __rtruediv__(self,b): return (self**-1)*b
    def deriv(self,k):
        if k not in (1,2): return nil
        a=empty.copy()
        for t,(i,j) in enumerate(powers):
            if k==1 and i: a[idx[i-1,j]]=i*self.a[t]
            if k==2 and j: a[idx[i,j-1]]=j*self.a[t]
        return T(a)

nil=T(0)
def base(x,k):
    v=T(R(x))
    v.a[idx[int(k==1),int(k==2)]]=R(1)
    return v

def exp(x):
    delta=x-x.c
    val=T(1)
    for k in range(deg,0,-1):
        val=1+delta*val/k
    return val*mp.exp(x.c)

def log(x):
    u=(x-x.c)/x.c
    return mp.log(x.c)+sum((-1)**(j-1)*u**j/j for j in range(1,deg+1))

def sincos(x):
    a=exp(I*x)
    b=exp(-I*x)
    return T([t.imag/2 for t in (a-b).a]), T([t.real/2 for t in (a+b).a])

def sqrt(x): return x**R('.5')
def mat(fn): return [[fn(i,j) for j in D] for i in D]
def peak(seq): return max(abs(t) for t in seq)
def ps(x): return mp.nstr(x,9).replace(' ','')
def perm(*seq):
    if len(set(seq))<len(seq): return 0
    return (-1)**sum(x>y for x,y in combinations(seq,2))

def curzon(rho,y):
    # Weyl cylinders, mass one.
    a=rho**2+y**2
    b=exp(-2/sqrt(a))
    c=exp(-rho**2/a**2)/b
    return (-b, c, c, rho**2/b, nil), R(0)

def kasner(x,y):
    # Traceless logarithmic rates 2/3 +/- i, -4/3 in a Lorentzian slice.
    k=R('.6')
    sn,cs=sincos(k*x)
    ell=log(sn/(1+cs))
    s,c=sincos(2*ell)
    a=sn**(R(2)/3)
    v=a*exp(4*ell/3)
    return (-v*c,T(1),a*exp(-8*ell/3),v*c,v*s), k*k/9

def shear(x,y):
    # Columns (2,3) and (1/5,2) in the old Killing basis. This makes
    # the time generator spacelike at the point used in the calculation.
    (a,c,d,b,e),h=kasner(x,y)
    m=R(1)/5
    return (4*a+12*e+9*b,c,d,m*m*a+4*m*e+4*b,2*m*a+(4+3*m)*e+6*b),h

def quad(s,d):
    # U_ext = q*(z^2-rho^2/2). Coordinates s,d are dimensionless.
    q=R('.028')
    x=(exp(s)+exp(-s))/2
    ysin,y=sincos(d)
    zz=x*y
    rho2=(x*x-1)*ysin**2
    redshift=exp(2*q*(zz**2-rho2/2))
    gam=-2*q*x*ysin**2 + q*q*rho2*(rho2/4-2*zz**2)
    a=(x+1)**2/redshift
    b=a*exp(2*gam)
    return (-redshift*(x-1)/(x+1), b, b, a*ysin**2, nil), R(0)

def pd(r,p,b,n):
    h=R('.005')
    a=R('.6')
    k=a*a
    e=1-h*k
    q=k-2*r+e*r*r-2*b*n*r**3-(h+b*b*k)*r**4
    u=k+2*n*p-e*p*p+2*b*p**3-(h+b*b*k)*p**4
    scale=(1-b*r*p)**(-2)/(r*r+p*p)
    return ((u-q)*scale,1/(scale*q*(1-b*r*p)**4),1/(scale*u*(1-b*r*p)**4),
            (u*r**4-q*p**4)*scale,-(q*p*p+u*r*r)*scale), h

def run(tag,x0,y0,make,*,pdparam=None):
    x,y=base(x0,1),base(y0,2)
    inputs,h=make(x,y)
    g=mat(lambda i,j: inputs[i] if i==j else inputs[4] if {i,j}=={0,3} else nil)
    # Construct an orthonormal tetrad using Gram-Schmidt. Columns are
    # contravariant vectors. This tetrad need not be a principal tetrad.
    det=g[0][0]*g[3][3]-g[0][3]**2
    assert det.c<0 and all(g[j][j].c>0 for j in (1,2,3))
    E=mat(lambda i,j:nil)
    E[0][0]=sqrt(-g[3][3]/det)
    E[3][0]=-E[0][0]*g[0][3]/g[3][3]
    for j in (1,2,3): E[j][j]=1/sqrt(g[j][j])
    inv=mat(lambda i,j:sum((eps[a]*E[i][a]*E[j][a] for a in D if E[i][a] is not nil and E[j][a] is not nil),nil))
    # Coordinate Levi-Civita connection and R^a_{bcd} via its curvature.
    conn={}
    for i,b,c in product(D,repeat=3):
        ent=sum((inv[i][a]*(g[a][b].deriv(c)+g[a][c].deriv(b)-g[b][c].deriv(a))/2
                for a in D if inv[i][a] is not nil),nil)
        if any(ent.a): conn[i,b,c]=ent
    def G(*args): return conn.get(args,nil)
    def upper(i,j,c,d):
        return G(i,d,j).deriv(c)-G(i,c,j).deriv(d)+sum(
            (G(i,u,n)*G(n,v,j)*sign for n in D for u,v,sign in ((c,d,1),(d,c,-1))
             if (i,u,n) in conn and (n,v,j) in conn),nil)
    def lower(i,j,c,d):
        return sum((g[i][u]*upper(u,j,c,d) for u in D if g[i][u] is not nil),nil)
    # Pull back to frame and subtract the constant-curvature contribution.
    wedge={}
    for i,j in P:
        wedge[i,j]=[(a,b,E[a][i]*E[b][j]-E[a][j]*E[b][i]) for a,b in P
            if (E[a][i] is not nil and E[b][j] is not nil) or (E[a][j] is not nil and E[b][i] is not nil)]
    rf={}
    for (i,j),(c,d) in product(P,repeat=2):
        rf[i,j,c,d]=sum((s*t*lower(a,b,u,v) for a,b,s in wedge[i,j] for u,v,t in wedge[c,d]),nil)
    def frame(i,j,k,l):
        if i==j or k==l: return nil
        return rf[min(i,j),max(i,j),min(k,l),max(k,l)]*(1 if (i-j)*(k-l)>0 else -1)
    def coeff(i,j,k,l):
        return eps[i]*eps[j]*(int(i==k and j==l)-int(i==l and j==k))
    ric=peak(sum(eps[a]*frame(a,b,a,d).c for a in D)-3*h*(eps[b] if b==d else 0)
             for b,d in product(D,repeat=2))
    W={}
    for a,b,c in cyclic:
        for i in (1,2,3):
            W[a,i]=-(frame(0,a,0,i)+I*frame(b,c,0,i)+h*(i==a))
    # Reversal odd 2x2 block and even 33 line. Select simple eigenvalue
    # by larger modulus here. This is a local choice in each experiment.
    dif=(W[1,1]-W[2,2])/2
    mid=(W[1,1]+W[2,2])/2
    root=sqrt(dif*dif+W[1,2]*W[2,1])
    lam=mid+root if abs((mid+root).c)>=abs((mid-root).c) else mid-root
    w=-lam/2
    f=W[3,3]-w
    z=(-1/w)**(R(1)/3)
    v=z*z*f
    gap=min(abs(3*w.c+f.c), abs(3*w.c-f.c))
    a,b=max(((W[1,2],lam-W[1,1]),(lam-W[2,2],W[2,1])),
            key=lambda row:peak(t.c for t in row))
    n=sqrt(a*a+b*b)
    U=mat(lambda i,j:nil)
    for (i,j,k),t in zip(cyclic,(a/n,b/n,nil)):
        U[0][i],U[i][0]=t,-t
        U[j][k],U[k][j]=-I*t,I*t
    # Differentiate U as a two-form on the moving frame. omega is the
    # tetrad connection on frame vectors, computed from the coordinate one.
    V=[[E[i][a].c for a in D] for i in D]
    cov=mat(lambda a,i:eps[a]*sum(V[j][a]*g[j][i].c for j in D))
    omega={}
    for k,b in product(D,repeat=2):
        vals=[sum(V[j][k]*E[i][b].deriv(j).c for j in D)+
              sum(V[j][k]*V[l][b]*G(i,j,l).c for j,l in product(D,repeat=2))
              for i in D]
        for a in D: omega[k,a,b]=sum(cov[a][i]*vals[i] for i in D)
    def df(t,k): return sum(V[i][k]*t.deriv(i).c for i in (1,2))
    def gradU(k,i,j):
        return df(U[i][j],k)-sum(omega[k,a,i]*U[a][j].c+omega[k,a,j]*U[i][a].c for a in D)
    # Use the full 6-by-6 Riemann operator to obtain S2. Its action on
    # self-dual arguments equals the complex chiral action with factor 1/4.
    du={(k,i,j):gradU(k,i,j) for k in D for i,j in P}
    s1=2*sum(eps[k]*eps[i]*eps[j]*du[k,i,j]**2 for k in D for i,j in P)
    s2=2*sum(eps[k]*eps[i]*eps[j]*eps[a]*eps[b]*du[k,i,j]*du[k,a,b]*
          (rf[i,j,a,b].c-h*coeff(i,j,a,b)) for k in D for (i,j),(a,b) in product(P,repeat=2))
    def wave(t):
        return sum(inv[i][j].c*(t.deriv(i).deriv(j).c-
                    sum(G(l,i,j).c*t.deriv(l).c for l in (1,2)))
                   for i,j in product(D,repeat=2))
    def normgrad(t): return sum(eps[k]*df(t,k)**2 for k in D)
    def A(col):
        return sum(eps[i]*eps[j]*U[i][j].c*V[r][i]*V[q][j]*g[col][q].deriv(r).c
                  for i,j in product(D,repeat=2) for r in (1,2) for q in O)/2
    def B(col):
        return sum(eps[i]*df(z,i)*U[i][j].c*cov[j][col] for i,j in product(D,repeat=2))
    aa,bb={k:A(k) for k in O},{k:B(k) for k in O}
    def pair(one,two):
        return sum(inv[i][j].c*one[i]*two[j] for i,j in product(O,repeat=2))
    boxw=wave(w)
    w9=6*h*w.c+6*w.c**2-2*f.c**2-w.c*s1/2-s2/4
    z9= -w9/(3*w.c)+4*normgrad(w)/(9*w.c**2)
    regular=12*w.c-6*h-2*z9-2*normgrad(z)/z.c**2-s1/6-s2/(12*w.c)
    pole=4*pair(aa,aa)
    drift=-8*pair(aa,bb)/z.c
    pot=regular+pole+drift
    boxv=wave(v)
    tr2=sum(W[i,j].c*W[j,i].c for i,j in W)
    errors=dict(ric=ric,trace=abs(sum(W[i,i].c for i in (1,2,3))),
                split=abs(tr2/2-3*w.c**2-f.c**2),
                w9=abs(boxw-w9),z9=abs(wave(z)/z.c-z9),wave=abs(boxv+pot*v.c))
    info=dict(gap=gap,abs_f=abs(f.c),ReV=pot.real,ImV=pot.imag)
    if pdparam is None:
        assert gap>R('1e-8') and abs(f.c)>R('1e-55')
        errors['Vratio']=abs(pot+boxv/v.c)
        info['flip_drift']=abs(boxv+(pot-2*drift)*v.c)
        if tag.startswith('Kas'):
            info['twist']=abs((g[0][3]/g[0][0]).deriv(1).c)
            assert info['twist']>1 and abs(pot.imag)>R('1e-4')
        if tag=='Sheared':
            info['g00']=g[0][0].c
            assert g[0][0].c>0
        if tag.startswith('Q'):
            info['negV_scaled']=-pot.real/(1/x.c**2+1/y.c**2)
            info['f_scaled']=abs(f.c)/(x.c*y.c)**2
            assert info['negV_scaled']>0
        if tag.startswith('Q-corner'):
            q=R('.028')
            info['lead_err']=abs(info['negV_scaled']-mp.exp(2*q))
            boost=mp.exp(2*q)/4
            info['gram_err']=max(abs(g[0][0].c/(boost*x.c)**2+4*mp.exp(-2*q)),
                                 abs(g[3][3].c/y.c**2-4*mp.exp(-2*q)))
            info['A_err']=max(abs(abs(aa[0].real)/boost-1),abs(aa[0].imag),
                              abs(abs(aa[3].imag)-1),abs(aa[3].real))
    else:
        # External comparison against the predicted PD eigenline and
        # primary. Contract coordinate-gradient z with U to solve for xi.
        b,n=pdparam
        r,p=x.c,y.c
        L=1-b*r*p
        zeta=(r-I*p)/L
        c=(1/(1-I*n))**(R(1)/3)
        forms=mat(lambda u,v:sum(cov[i][u]*cov[j][v]*U[i][j].c for i,j in product(D,repeat=2)))
        sg=1 if forms[0][1].real>0 else -1
        reference={(0,1):1,(0,2):-I,(0,3):0,(1,2):0,(1,3):-p*p,(2,3):-I*r*r}
        xi=[sg*sum(V[j][a]*eps[a]*eps[i]*df(z,i)*U[i][a].c for i,a in product(D,repeat=2))
            for j in D]
        errors.update(pd_f=abs(f.c),pd_w=abs(w.c+(1-I*n)/zeta**3),
                      pd_z=abs(z.c-c*zeta),
                      pd_U=peak(sg*forms[i][j]*L**2-reference[i,j] for i,j in P),
                      pd_xi=peak(t-s for t,s in zip(xi,(c,0,0,-I*b*c))))
        vector=[sum(cov[i][u]*xi[u] for u in D) for i in D]
        errors['CKY']=peak(sg*(df(z,k)*U[i][j].c+z.c*du[k,i,j])+
            sum(vector[m]*(coeff(m,k,i,j)+I*perm(m,k,i,j)) for m in D)
            for k in D for i,j in P)
        info.update(ImXiTau=xi[0].imag,ImXiPsi=xi[3].imag)
        if n: info['wrongNUT']=abs(w.c+(1+I*n)/zeta**3)
        if p==0 and b==0:
            rr=sum(cov[i][0]*cov[j][1]*cov[k][2]*cov[l][3]*frame(i,j,k,l).c
                  for i,j,k,l in product(D,repeat=4))
            info['R0123']=rr
            errors['nutSign']=abs(rr-2*n/r)
        if n==0 and b==0:
            a=R('.6')
            q=(r*r+a*a)*(1-h*r*r)-2*r
            u=(a*a-p*p)*(1+h*p*p)
            qr=2*r*(1-h*r*r)-2*h*r*(r*r+a*a)-2
            up=-2*p*(1+h*p*p)+2*h*p*(a*a-p*p)
            errors['Vref']=abs(pot+18*h+(qr*qr/q+up*up/u)/(r*r+p*p))
            if tag=='KdS-critical':
                errors['sharp']=abs(pot+18*h)
    observables=(w.c,f.c,z.c,boxv,pot,s1,s2,regular,pole,drift)
    if tag=='Sheared':
        errors['basis']=peak(a-b for a,b in zip(observables,saved['Kasner(2.73)']))
    saved[tag]=observables
    print(tag,ps(x.c),ps(y.c),' '.join(f'{k}={ps(val)}' for k,val in {**info,**errors}.items()),flush=True)
    for key,val in errors.items():
        worst[key]=max(worst.get(key,0),val)
    tests.append((tag,info))

def evaluate_samples(short):
    print('Python',sys.version.split()[0], 'mpmath',mp.__version__, 'dps',mp.mp.dps, 'short',short)
    for x,y in [('1.9','.8'), ('.82','-1.21'), ('2.12','-.13')]:
        run('Curzon('+x+')',x,y,curzon)
    for x in ('2.15','2.73','3.29'):
        run('Kasner('+x+')',x,'0',kasner)
    run('Sheared','2.73','0',shear)
    for b,n,p in [('.08','.12','.2'),('-.05','-.14','-.18'),('0','.12','0'),('.08','0','.16'),('0','0','.27')]:
        b,n=R(b),R(n)
        run('PD(b='+ps(b)+',n='+ps(n)+')','3',p,lambda x,y:pd(x,y,b,n),pdparam=(b,n))
    rcrit=mp.findroot(lambda x:2*x*(1-R('.005')*(2*x*x+R('.36')))-2,(9,10))
    run('KdS-critical',rcrit,'0',lambda x,y:pd(x,y,R(0),R(0)),pdparam=(R(0),R(0)))
    for j in (2,4,6):
        run(f'Q-horizon{j}',R(10)**(-j),'.92',quad)
        run(f'Q-axis{j}','.63',R(10)**(-j),quad)
    for j in ([3] if short else [1,2,3]):
        for k in ([-5,0,5] if short else range(-5,6)):
            run(f'Q-corner(j={j},k={k})',R(10)**(-j+min(0,k)),R(10)**(-j-max(0,k)),quad)
    print('worst_absolute_errors', ' '.join(f'{key}={ps(v)}' for key,v in worst.items()))
    print('min_drift_sign_mutation_residual',ps(min(q['flip_drift'] for t,q in tests if 'flip_drift' in q)))
    for key in ('negV_scaled','f_scaled','lead_err','gram_err','A_err'):
        vals=[q[key] for t,q in tests if t.startswith('Q-corner')]
        print('corner',key,ps(min(vals)),ps(max(vals)))
    assert peak(worst.values())<R('1e-60')
    print('PASS samples',len(tests))

if __name__=='__main__':
    short=len(sys.argv)>2
    start=mp.mp.dps
    records=[]
    for prec in (start,start+30):
        mp.mp.dps=prec
        worst={}
        tests=[]
        saved={}
        evaluate_samples(short)
        assert len(tests)==len(saved)
        records.append(saved)
    lo,hi=records
    assert set(lo)==set(hi)
    worst_delta=peak(x-y for k in hi for x,y in zip(lo[k],hi[k]))
    print('max absolute change over 10 observables per sample',ps(worst_delta))
    for key in ('Curzon(1.9)','Kasner(2.73)','PD(b=0.08,n=0.12)','Q-corner(j=3,k=-5)','Q-corner(j=3,k=5)'):
        print('V',key,mp.nstr(hi[key][4],68))
    assert worst_delta<R('1e-60')
    print('PASS precision replay')
