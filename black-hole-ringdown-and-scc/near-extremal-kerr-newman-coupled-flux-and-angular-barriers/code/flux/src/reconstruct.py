"""Reconstruct in Q[alpha^2] by univariate exact interpolation. No reference f1.py."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from flint import fmpq as Q, fmpq_poly as Poly, arb as A, ctx
import flint, platform, math
ctx.threads=1
X=Poly([0,1])
# Bernoulli via power-series inversion of (exp z - 1)/z
B=[Q(1)]
for j in range(1,11):
    B.append(-sum(B[j-i]/math.factorial(i+1) for i in range(1,j+1)))
M={k:abs(B[k+1])*math.factorial(k)/2 for k in range(1,10,2)}
def paired(a,t,order,fermion):
    therm,step=Poly(),Q(0)
    for m in ([Q(1,2)] if fermion else [Q(0),Q(1),Q(2)]):
        h=a*m
        s=X+h
        if fermion: L=s**2*(1+4*X**2)
        else:
            D=[1-t,1+t/2,0][int(m)]
            H=[1-t,1-t/2,1+t][int(m)]
            g=D*(4+X**2)+H*((4-m*m)*a*a+s**2)-(3*t*h*X if m==1 else 0)
            L=Q(4,9)*s**3*X*(1+X**2)*g
        # First variation applied diagonally to x^j, with one index shift.
        f=-X*L/4 if not order else sum((-Q(2*j+5,2)*X-Q(2*j+1,2)*h)*c*X**j
                                        for j,c in enumerate(L.coeffs())) + Poly()
        if order: assert f==L*(s/2-X)-(s*X*L).derivative()
        assert f.degree() <= (5 if fermion else 9)
        if not fermion: assert f(0)==0
        if m==0: assert f(-X)==-f
        therm+=f if m==0 else f-f(-X)
        # Negative-x strip, with occupation reflected across zero.
        step+=(1 if fermion else -1)*(f.integral()(0)-f.integral()(-h))
    assert therm(-X)==-therm
    return step+sum(therm[k]*v*(1-Q(1,2**k) if fermion else 1) for k,v in M.items())
def interpolate(t,order,fermion=False):
    f,w=Poly(),Poly([1])
    for j in range(4 if fermion else 6):
        a=Q(j,3)
        f+=w*((paired(a,t,order,fermion)-f(a*a))/w(a*a))
        w*=X-a*a
    for a in [Q(19,20),Q(7,3),Q(17,11)]:
        assert f(a*a)==paired(a,t,order,fermion)
    return f
def laws():
    ans={}
    for name,t in [('pole',Q(1)),('equator',Q(-1,2)),('mean',Q(0)),('nu',Q(0))]:
        ans[name]=tuple(interpolate(t,k,name=='nu') for k in (0,1))
    ans['quadrupole']=tuple(p-f for p,f in zip(ans['pole'],ans['mean']))
    for f,q,e in zip(ans['mean'],ans['quadrupole'],ans['equator']):assert f-q/2==e
    return ans
def ev(f,y):
    tot=A(0)
    for c in f.coeffs()[::-1]:tot=tot*y+A(c)
    return tot
def root(f,bits):
    # Descartes plus rational bisection in y, strictly opposite endpoint signs.
    signs=[int(c>0) for c in f.coeffs() if c]
    assert signs[0]==0 and signs[-1]==1 and signs==sorted(signs)
    l,r=Q(0),Q(4)
    for i in range(bits-8):
        mid=(l+r)/2
        if f(mid)>0:r=mid
        else:l=mid
    assert f(l)<0<f(r)
    return l,r
def certify(data,bits):
    ctx.prec=bits
    print('precision',bits)
    for k,v in M.items():
        check=A(k+1).zeta()*math.factorial(k)/(2*A.pi())**(k+1)
        assert check.contains(A(v)) or check.overlaps(A(v))
        assert check.rel_accuracy_bits()>bits-15
    for name,(f,g) in data.items():
        if name=='quadrupole':continue
        l,r=root(f,bits)
        y=A(l).union(A(r))
        assert y.contains(A(l)) and y.contains(A(r)) and ev(f,y).contains(0)
        a=y.sqrt()
        v=2*a*ev(f.derivative(),y)
        assert v>0
        u=-ev(g,y)/v
        lam=a/(1+y).sqrt()
        b=u/((1+y)*(1+y).sqrt())
        assert b>0
        print(name,'bracket_y',l,r)
        for tag,z in [('alpha',a),('lambda',lam),('F1',ev(g,y)),('Fprime',v),('dalpha',u),('dlambda',b)]:
            assert z.rel_accuracy_bits()>=bits-25
            print(name,tag,z.str(66 if bits==256 else 136),z.rel_accuracy_bits())
            unit=10**55
            k=int((z*unit).floor().unique_fmpz())
            assert z>A(Q(k,unit)) and z<A(Q(k+1,unit))
            print('floor55',name,tag,k)
    # Consequence of Env at the first demonstration point.
    y=Q(69**2,100**2-69**2)
    d=A(Q(1,500))
    er=100*d*d*(1+(1/d).log())
    for name in ('pole','equator'):
        f,g=data[name]
        band=(A(f(y))+d*A(g(y)))+A(0,er)
        assert (band>0 if name=='pole' else band<0)
        print('Env .002 .69',name,'F',A(f(y)).str(18),'F1',A(g(y)).str(18),'interval',band.lower().str(15),band.upper().str(15))
    # A witness against the rounded-band assertion: exact linear surrogate obeys Env.
    y=Q(7073**2,10000**2-7073**2)
    f,g=data['equator']
    print('rounded-edge F,F1',A(f(y)).str(18),A(g(y)).str(18))
    for k in [1000000,10000]:
        d=A(1)/k
        er=100*d*d*(1+(1/d).log())
        z=A(f(y))+d*A(g(y))+A(0,er)
        assert (z>0 if k==1000000 else z<0)
        print('lambda=.7073 d=1/'+str(k),z.str(16))
if __name__=='__main__':
    print(platform.platform(),platform.python_version(),flint.__version__,flint.__FLINT_VERSION__)
    print('moments',M)
    data=laws()
    for name,(f,g) in data.items():
        print(name,'F',f.coeffs(),'F1',g.coeffs())
    for bits in (256,512):certify(data,bits)
