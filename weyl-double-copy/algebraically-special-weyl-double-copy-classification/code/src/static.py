"""Static vacuum in Weyl coordinates. Exact Taylor jets and self-dual Maxwell curl."""
import sympy as s
data=open("metrics.tsv","w")
R,Z=s.symbols('R Z')
# raw second derivatives in order 1,R,Z,RR,RZ,ZZ
def J(x):
    return x if isinstance(x,Jet) else Jet(x)
class Jet:
    def __init__(self,*x):
        self.v=tuple(map(s.factor,x))+(s.S.Zero,)*(6-len(x))
    def __getitem__(self,i):return self.v[i]
    def __add__(f,g):return Jet(*(i+j for i,j in zip(f.v,J(g).v)))
    __radd__=__add__
    def __neg__(f):return Jet(*(-i for i in f.v))
    def __sub__(f,g):return f+-g
    def __rsub__(f,g):return -f+g
    def __mul__(f,g):
        g=J(g)
        c=[x*g[0]+y*f[0] for x,y in zip(f.v,g.v)]
        c[0]=f[0]*g[0]
        for k,(i,j) in enumerate([(1,1),(1,2),(2,2)],3): c[k]+=f[i]*g[j]+f[j]*g[i]
        return Jet(*c)
    __rmul__=__mul__
    def __pow__(f,k):
        k=s.Rational(k)
        if k==2:return f*f
        assert f[0]!=0
        t=(f-f[0])*(1/f[0])
        return (1+k*t+k*(k-1)/2*t*t)*(f[0]**k)
    def __truediv__(f,g):return f*J(g)**(-1)
    def __rtruediv__(f,g):return f**(-1)*g
    def exp(f):
        t=f-f[0]
        return 1+t+t*t/2
    def r(f):return Jet(f[1],f[3],f[4])
    def z(f):return Jet(f[2],f[4],f[5])
def root(f): return f**s.Rational(1,2)
def witness(alpha,A,H):
    p,q,l=alpha
    N=p*p+q*q+l*l
    c=(H*l).z()/H
    d=-(H*l).r()/H
    e=q.r()-p.z()
    div=((A*H*p).r()+(A*H*q).z())/(A*H)
    chi=(c*p+d*q+e*l)/(A*N)
    i=(-div*p-q*e+l*d)/N
    j=(-div*q-l*c+p*e)/N
    k=(-div*l-p*d+q*c)/N
    for v in [i*p+j*q+k*l+div,c+j*l-k*q-chi*A*p,d+k*p-i*l-chi*A*q,e+i*q-j*p-chi*A*l]:
        assert v.v[:3]==(0,0,0)
    return list(map(s.simplify,[chi[1],chi[2],(H*k)[1],(H*k)[2],j[1]-i[2]]))
def run(name,U,k,R0,Z0,control=False):
    at={R:R0,Z:Z0}
    def jet(F):
        return Jet(*(s.diff(F,R,i,Z,j).subs(at) for i,j in [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]))
    r=jet(R)
    ur,uz,kr,kz=[jet(s.diff(f,t)) for f in (U,k) for t in (R,Z)]
    urr,urz,uzz=[jet(s.diff(U,i,j)) for i,j in [(R,R),(R,Z),(Z,Z)]]
    for f in (urr+uzz+ur/r,kr-r*(ur*ur-uz*uz),kz-2*r*ur*uz):
        assert f.v==(0,)*6
    cr,cz=kr-ur,kz-uz
    M=urr+ur*ur-cr*ur+cz*uz
    N=uzz+uz*uz+cr*ur-cz*uz
    D=urz+ur*uz-cr*uz-cz*ur
    L=ur/r-ur*ur-uz*uz
    assert (M+N+L).v==(0,)*6
    B=root((M-N)**2+4*D**2)
    if M[0]<N[0]:B=-B
    lam=[(M+N+B)/2,(M+N-B)/2,L]
    print(name,at,'vacuum jets PASS, reduced eigenvalues',[x[0] for x in lam])
    assert (len(set(x[0] for x in lam))==3) != control
    if control:return
    q=2*D/(M-N+B)
    g=1/root(1+q*q)
    basis=[[g,q*g,J(0)],[-q*g,g,J(0)],[J(0),J(0),J(1)]]
    A=(jet(k)-2*jet(U)).exp()
    H=r/R0*(-jet(k)).exp()
    print(name,*(str(v) for f in [M,N,D,L,A,H] for v in f.v),file=data,flush=True)
    for i,j,n in [(0,1,2),(1,2,0),(2,0,1)]:
        for sign in [1,-1]:
            ratio=root((lam[n]-lam[j])/(lam[i]-lam[n]))*sign
            alpha=[x+ratio*y for x,y in zip(basis[i],basis[j])]
            defects=witness(alpha,A,H)
            print('  shift',n,'sign',sign,'domega',defects)
            assert all(v.is_zero is not None for v in defects)
            assert any(v.is_zero is False for v in defects)
X=(s.sqrt(R*R+(Z-1)**2)+s.sqrt(R*R+(Z+1)**2))/2
Y=Z/X
run('Curzon',-1/s.sqrt(R*R+Z*Z),-R**2/(2*(R*R+Z*Z)**2),s.Rational(12,5),0)
for delta in (1,2,3):
    run('ZV'+str(delta),delta*s.log((X-1)/(X+1))/2,
        delta**2*s.log((X**2-1)/(X**2-Y**2))/2,s.Rational(12,5),0,delta==1)
data.close()
