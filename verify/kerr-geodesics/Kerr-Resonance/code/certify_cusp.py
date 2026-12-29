"""Parametric interval Newton/Krawczyk proof. Run with Python 3 and python-flint 0.9.
No pilot data files needed. All comparisons for acceptance use Arb balls.
"""
import sys
from flint import arb as B, arb_mat as Mat, arb_poly as Poly, ctx
from math import comb
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O")
ctx.prec = 200
N = 8
def pm(r):
    return B(0,abs(r).upper())

class TM:
    """Interval polynomial on [-1,1], error absorbed in constant coefficient."""
    def __init__(self,p):
        if not isinstance(p,Poly):
            p=Poly([p])
        if p.degree()>N:
            p=p.truncate(N+1)+pm(sum(map(abs,p.coeffs()[N+1:])))
        self.p=p
    def val(self):
        return self.p[0]+pm(sum(map(abs,self.p.coeffs()[1:]),B(0)))
    def __neg__(self):return TM(-self.p)
    def __add__(self,x):return TM(self.p+poly(x))
    __radd__=__add__
    def __sub__(self,x):return TM(self.p-poly(x))
    def __rsub__(self,x):return TM(poly(x)-self.p)
    def __mul__(self,x):return TM(self.p*poly(x))
    __rmul__=__mul__
    def __truediv__(self,x):return self*inv(x)
    def __rtruediv__(self,x):return inv(self)*x
def poly(x):return x.p if isinstance(x,TM) else x
def val(x):return x.val() if isinstance(x,TM) else x
def horner(x,c):
    y=c[-1]
    for b in reversed(c[:-1]):y=x*y+b
    return y
def inv(x):
    if not isinstance(x,TM):return B(1)/x
    c=x.p[0].mid()
    d=1-x*(1/c)
    assert abs(d.val())<1
    # exact finite geometric identity
    return horner(d,[1/c]*(N+1)+[1/x.val()])

class Jet:
    """Q Taylor coefficients through degree three."""
    def __init__(self,*c):self.c=c+(0,)*(4-len(c))
    def __getitem__(self,i):return self.c[i]
    def __neg__(self):return Jet(*(-x for x in self.c))
    def __add__(self,x):
        if isinstance(x,Jet):return Jet(*(a+b for a,b in zip(self.c,x.c)))
        return Jet(self[0]+x,*self.c[1:])
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        if not isinstance(x,Jet):return Jet(*(a*x for a in self.c))
        return Jet(*(sum(self[j]*x[i-j] for j in range(i+1)) for i in range(4)))
    __rmul__=__mul__
    def reciprocal(self):
        b=inv(self[0])
        c=[b]
        for i in range(1,4):c.append(-b*sum(self[j]*c[i-j] for j in range(1,i+1)))
        return Jet(*c)
    def __truediv__(self,x):return self*(x.reciprocal() if isinstance(x,Jet) else inv(x))

def hyper(x):
    # H and H' as Q jets. Taylor-expand H^(i)/i! in path coordinate.
    z=x[0]
    tm=isinstance(z,TM)
    c=z.p[0].mid() if tm else z
    m=abs(val(z)).upper()
    assert m<1
    k=N if tm else 0
    def coeff(u,j):
        return u.hypgeom_2f1(B(1)/4+j,B(3)/4+j,1+j)*(
            B(1)/4).rising(j)*(B(3)/4).rising(j)/(B(j).fac()**2)
    a=[coeff(c,j) for j in range(k+5)]
    if tm:
        d=z-c
        a=[horner(d,[a[i+j]*comb(i+j,i) for j in range(N+1)]+
                 [pm(coeff(m,i+N+1)*comb(i+N+1,i))]) for i in range(5)]
    y=Jet(0,*x.c[1:])
    return horner(y,a[:4]),horner(y,[a[i+1]*(i+1) for i in range(4)])

def radial(r,w,J,C,k):
    return (((r*(-w)+2)*r-J)*r+2*C)*r-k, ((r*(-4*w)+6)*r-2*J)*r+2*C

def inner(w,J,C,k,seed):
    args=w,J[0],C[0],k[0]
    if isinstance(seed,TM):
        # uniform scalar interval Newton about polynomial root predictor
        f,_=radial(seed,*args)
        rad=abs(f.val()).upper()*1000+B('1e-42')
        _,s=radial(seed+pm(rad),*args)
        assert abs(s.val())>0
        err=-f.val()/s.val()
        assert abs(err)<rad
        r=seed+err
    else:
        r=B(seed)
        for _ in range(13):
            f,s=radial(r,*args)
            r=(r-f/s).mid()
    p=Jet(r)
    _,s=radial(r,*args)
    si=inv(s)
    for i in range(1,4):
        f,_=radial(p,w,J,C,k)
        p=Jet(*p.c[:i],-f[i]*si)
    _,s=radial(p,w,J,C,k)
    return p,s.reciprocal()

def sqrt0(x):
    if not isinstance(x,TM):return x.sqrt()
    c=x.p[0].mid()
    d=x*(1/c)-1
    assert abs(d.val())<1
    a=[c.sqrt()]
    for i in range(1,N+2):a.append(a[-1]*(3-2*i)/(2*i))
    a[-1]=pm(a[-1]/(1-abs(d.val())))
    return horner(d,a)

def evaluate(z,seeds=('1.07','.04')):
    # z=(spin,energy,L,Q); logarithmic gradients at fixed other labels
    a,e,l,q=z
    w=1-e*e
    A=a*a*w
    Q=Jet(q,1)
    J=Q+(l*l+A)
    C=Q+(l-a*e)*(l-a*e)
    k=Q*(a*a)
    g,ig=inner(w,J,C,k,seeds[0])
    b,ib=inner(w,J,C,k,seeds[1])
    s=g+b
    X=1-s*(w*B('.5'))
    D=J-3*s*X
    M=X-g*w
    T=X-b*w
    S=M*T-D*w
    iD=D.reciprocal()
    iJ=J.reciprocal()
    u=(g-b)*iD
    v=S*u*u
    t=Q*(4*A)*iJ*iJ
    Ht,dt=hyper(t)
    Hv,dv=hyper(v)
    ht=dt/Ht
    hv=dv/Hv
    nu=sqrt0(D[0]*iJ[0])*Ht[0]/Hv[0]
    def grad(dD,dJ,dt,dv):
        return (iD*dD-iJ*dJ)*B('.5')+ht*dt-hv*dv
    def shift(j):return Jet(j[1],j[2]*2,j[3]*3)
    F=grad(shift(D),shift(J),shift(t),shift(v))
    cols=[]
    ds=[]
    for da,de,dl in [(1,0,0),(0,1,0),(0,0,1)]:
        dw=-2*e*de
        dA=a*a*dw+2*a*w*da
        dJ=2*l*dl+dA
        dC=2*(l-a*e)*(dl-da*e-a*de)
        def dr(r,i):
            return (((r*r*dw+dJ)*r-2*dC)*r+Q*(2*a*da))*i
        dg=dr(g,ig)
        db=dr(b,ib)
        dX=-((dg+db)*w+s*dw)*B('.5')
        dD=-3*((dg+db)*X+s*dX)+dJ
        dS=(dX-dg*w-g*dw)*T+M*(dX-db*w-b*dw)-dD*w-D*dw
        du=(dg-db-u*dD)*iD
        y=grad(dD,dJ,Q*(4*dA)*iJ*iJ-2*t*iJ*dJ,dS*u*u+2*S*u*du)
        cols.append([nu*y[0],y[1],2*y[2]])
        ds.append(dS[0])
    cols.append([nu*F[0],F[1],2*F[2]])
    ds.append(S[1])
    return ([nu-B('2/5'),F[0],F[1],S[0]],list(map(list,zip(*cols)))+[ds],
            (g[0],b[0],X[0],D[0],S[0],M[0],T[0],J[0]))

# unknown indices, equation indices
spec={'corner':([0,1,2],[1,2,3]),'eq':([0,1,2],[0,1,2]),
      'target':([1,2,3],[0,1,2]),'bridge':([0,2],[1,2]),
      'fixed':([0,2,3],[0,1,2])}
starts={k:list(map(B,v.split())) for k,v in {
'corner':'.99671801274 .74210532315 1.57128104 0',
'eq':'.9971709367 .796493237 1.684865005 0',
'target':'.998 .889981056418604 1.869935247904121 .07983925085171',
'escape':'.99849944093 1 2.0899589 .222376033'}.items()}

def sub(j,rows,cols):return [[j[i][k] for k in cols] for i in rows]
def refine(kind,guess):
    cols,rows=spec[kind]
    z=[x.mid() for x in guess]
    for _ in range(10):
        f,j,p=evaluate(z)
        delta=Mat(sub(j,rows,cols)).solve(Mat([[f[i]] for i in rows]))
        for i,k in enumerate(cols):z[k]=(z[k]-delta[i,0]).mid()
        if all(abs(x)<B('1e-46') for x in delta.entries()):return z+list(x.mid() for x in p[:2])
    raise ArithmeticError(guess)
def det(j):
    if len(j)==1:return j[0][0]
    return sum(x*det([r[:i]+r[i+1:] for r in j[1:]])*(-1)**i for i,x in enumerate(j[0]))
def dot(a,b):return sum(x*y for x,y in zip(a,b))

def radii(kind,r):
    return [r*k for k in ([B('.01'),1,B('.2'),1] if kind=='fixed' else [B('.05'),1,1,1])]

def check(kind,c,r,vel=None):
    cols,rows=spec[kind]
    rs=radii(kind,r)
    z=[x+pm(rs[i]) if i in cols else x for i,x in enumerate(c[:4])]
    seeds=c[4:]
    f,_,p0=evaluate(c[:4],seeds)
    h,j,p=evaluate(z,seeds)
    # Same inner roots on center and tube by ordering; if real,
    # remaining roots are to the right of g for w >= 0.
    a,e,l,q=z
    w=1-e*e
    for g,b,X,D,S,M,T,J in [p0,p]:
        assert val(g)>1 and val(g)<B('1.12') and val(b)>B('-.2') and val(b)<B('.3')
        assert val(M)>0 and val(D)>0 and val(J)>0
        # M^2-S=w*(D-M*(g-b)); positive second factor even at infinity
        assert val(D-M*(g-b))>0
    assert val(a)>0 and val(a)<1 and val(e)>0 and val(l-a*e)>0
    assert val((g-1)*(g-1)+a*a-1)>0
    assert val(e*(g*g+a*a)-a*l)>0
    A=sub(j,rows,cols)
    C=Mat([[x.p[0].mid() for x in row] for row in A]).inv().mid().tolist()
    defects=[abs(val(dot(row,[f[i] for i in rows]))) for row in C]
    norms=[sum(abs(val(dot(row,v)-int(i==k))) *rs[cols[k]] for k,v in enumerate(zip(*A))) for i,row in enumerate(C)]
    assert all(d+n<rs[k]*B('.49') for d,n,k in zip(defects,norms,cols)), (kind, [float(x.upper()/r) for x in defects],[float(x.upper()/rs[k]) for x,k in zip(norms,cols)])
    nu=h[0]+B('2/5')
    U=nu*det(sub(j,[0,1],[1,2]))
    third=nu*j[2][3]
    assert val(third)>B('.07') and val(U)<B('-.2') and val(j[0][2])>0
    stats=[val(nu),val(third),val(U),val(S),val(det(A))]
    assert abs(stats[-1])>0
    if vel is not None:
        rhs=[-dot(j[i],vel) for i in rows]
        speed=list(vel)
        for i,k in enumerate(cols):
            speed[k]=det([row[:i]+[x]+row[i+1:] for row,x in zip(A,rhs)])/det(A)
        stats+= [val(speed[0]),val(speed[3]),val(dot(j[3],speed))]
        assert stats[-3]>0 and stats[-2]>0
        assert val(S)>0 or stats[-1]>0
    else:
        assert kind=='corner' or val(S)>0
    return stats

def point(name):
    kind='fixed' if name=='escape' else name
    z=refine(kind,starts[name])
    c=list(map(TM,z))
    for i in range(4):
        if i not in spec[kind][0]:c[i]=TM(starts[name][i])
    r=B('1e-32')
    bounds=check(kind,c,r)
    box=[x+pm(r) if i in spec[kind][0] else starts[name][i] for i,x in enumerate(z[:4])]
    reported={
        'corner':'.99671801274299068 .74210532315216617 1.57128104001316838 0 .39157575735142406',
        'eq':'.99717093670447627 .79649323704871142 1.68486500502949068 0 .4',
        'target':'.998 .88998105641860405 1.86993524790412146 .07983925085170991 .4',
        'escape':'.99849944093115230 1 2.08995889992003218 .22237603327204768 .4'}
    assert all(abs(x-B(y))<B('5e-18') for x,y in zip(box+[bounds[0]],reported[name].split()))
    if name=="corner":
        # Identify this point with the isolated circular optimum by shape.
        _,_,params=evaluate([TM(x) for x in box],c[4:])
        g=val(params[0])
        b=val(params[1])
        rho=val(params[2])/(1-box[1]**2)
        pshape=(g-1)/(g-b)
        dshape=1-(g-b)/(rho-b)
        assert B(".35149")<dshape<B(".35251")
        assert B(".08149")<pshape<B(".08251")
        print("corner in cusp rectangle d,p",dshape.str(16),pshape.str(16))
    print(name,*[str(x.str(21)) for x in box+[bounds[0]]],flush=True)
    print("rounded",name,reported[name],"error < 5e-18")
    return box
def path(kind,left,right,n,target=None):
    cols,_=spec[kind]
    vel=[B(0) if i in cols else y-x for i,(x,y) in enumerate(zip(left,right))]
    assert vel[1]>0
    @lru_cache(None)
    def node(i):
        t=B(i)/(N*n)
        return refine(kind,[x+(y-x)*t for x,y in zip(left,right)])
    prev=None
    allbounds=[]
    r=B('1e-10')
    linked=False
    for cell in range(n):
        xs=[2*B(i)/N-1 for i in range(N+1)]
        samples=[node(cell*N+i) for i in range(N+1)]
        c=[TM(Poly([v.mid() for v in Poly.interpolate(xs,list(y),algorithm='newton').coeffs()])) for y in zip(*samples)]
        t=TM(Poly([(2*B(cell)+1)/(2*n),B(1)/(2*n)]))
        for i in range(4):
            if i not in cols:c[i]=t*vel[i]+left[i]
        # Test overlap at the common grid point before enlarging the panels.
        # Check neighboring slice inclusions and link both ends to point proofs.
        for i in cols:
            assert abs(c[i].p(-1)-(left[i] if prev is None else prev[i]))<radii(kind,r)[i]/4
            if cell==n-1:assert abs(c[i].p(1)-right[i])<radii(kind,r)[i]/4
        # Save unexpanded mesh vertices. The same polynomials are certified
        # on the enlarged panels below. Round only for plotting.
        for side in ([-1,1] if cell==0 else [1]):
            xyz=[x.p(side) for x in c[:4]]
            coords=[format(float(x.mid()),".14f") for x in xyz]
            assert all(abs(x-B(y))+rad<B("2e-10")
                       for x,y,rad in zip(xyz,coords,radii(kind,r)))
            print("vertex",kind,cell+int(side==1),*coords)
        prev=[x.p(1) for x in c]
        if target is not None:
            v=2*n*(target[1]-left[1])/vel[1]-2*cell-1
            if abs(v)<1:
                assert all(abs(c[i].p(v)-target[i])<radii(kind,r)[i]/4 for i in cols)
                linked=True
        # Expand by 1/200 of the panel length at each internal edge.
        lo=-1-B(int(cell>0))/100
        hi= 1+B(int(cell<n-1))/100
        scale=Poly([(hi+lo)/2,(hi-lo)/2])
        c=[TM(x.p(scale)) for x in c]
        stats=check(kind,c,r,vel)
        if cell==0 and kind=='fixed':assert stats[3]>0
        if cell==0:allbounds=stats
        else:allbounds=[x.union(y) for x,y in zip(allbounds,stats)]
    if target is not None:
        assert linked
        print('Enclosed target on fixed path')
    assert allbounds[-1]>0
    limits={'fixed':[('.399','.401'),('.083','.369'),('-.631','-.222'),('.107','1.001'),
                     ('36','119'),('.00059','.0026'),('.131','.324'),('.486','1.401')],
            'bridge':[('.391','.401'),('.181','.620'),('-.889','-.401'),('-.001','.406'),
                      ('-713','-397'),('.00048','.0027'),('.079','.080'),('.242','.604')]}
    assert len(allbounds)==8
    for value,(lo,hi) in zip(allbounds,limits[kind]):
        assert B(lo)<value and value<B(hi),(kind,lo,value,hi)
    print(kind,n,'panels. Bounds (outward rounded to 1e-6):')
    for key,b in zip(['nu','nuQQQ','U','S','Jac','da/dt','dQ/dt','dS/dt'],allbounds):
        print(key,(b.lower()*10**6).floor().unique_fmpz(),(b.upper()*10**6).ceil().unique_fmpz(),flush=True)

def main(n=64):
    assert n>0
    print("Arb bits",ctx.prec,"degree",N,"Krawczyk < 0.49; point 1e-32 panel 1e-10 overlap extension 1/200")
    corner,eq,target,escape=map(point,starts)
    path('fixed',eq,escape,n,target)
    # Include the pilot's rounded E,Q as well as the exact endpoint.
    for i in (1,3):target[i]=target[i].union(starts['target'][i])
    path('bridge',corner,target,n)
    print("ALL PANELS VERIFIED")
if __name__=='__main__':main(*map(int,sys.argv[1:]))
