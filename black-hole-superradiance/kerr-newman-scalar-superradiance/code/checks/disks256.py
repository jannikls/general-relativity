if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Independent complex polydisk and point checks. python-flint 0.9.0, no project imports."""
if not __debug__: raise RuntimeError("Run with Python assertions enabled")
from itertools import combinations_with_replacement
from flint import acb as C, arb as R, ctx
from functools import lru_cache
import sys
ctx.prec=256
zero=R(0)
r0=R(1)/4000
mu0=R(4489)/10000
def moving(u): return (888*u)/1000+R(434792777-888*448905)/10**9
def axes(j,i):
    mid,scale,q,n=[('0.082','0.01','2.2',8),('0.4489','0.0035','2.8',6),('0.001','0.001','21',1)][j]
    mid,scale,q=map(R,(mid,scale,q))
    A=scale*(q+1/q)/2
    B=scale*(q-1/q)/2
    x=R(2*i+1-n)/n
    t=zero.max(abs(x)-R(1)/n)
    assert q>R(6)/5 and 0<=i<n
    # Deliberately enlarge even the published inflated disks.
    return mid+x*A, (A if n==1 else ((A/n)**2+B*B*(1-t*t)).sqrt())+R('2e-10')
@lru_cache(None)
def tables(d):
    # Repeated variable lists replace exponent coordinates.
    words=[w for n in range(d+1) for w in combinations_with_replacement(range(4),n)]
    edges=[(words.index(w),words.index(v),words.index(tuple(sorted(w+v)))) for w in words for v in words if len(w)+len(v)<=d]
    cuts=[sum(len(w)<k for w in words) for k in range(d+2)]
    rows=[[(i,j) for i,j,z in edges if z==k and j>0] for k in range(len(words))]
    return len(words),cuts,edges,rows
def dropped(a,b):
    return sum((a.layers[i]*sum(b.layers[a.d-i+1:]) for i in range(1,a.d+1)),zero)
class Jet:
    def __init__(self,d,v,e=zero):
        self.d=d
        self.v=v
        self.e=e.upper()
        cuts=tables(d)[1]
        self.layers=[sum((abs(t) for t in v[l:h]),zero).upper() for l,h in zip(cuts,cuts[1:])]
        self.size=sum(self.layers,zero).upper()
        self.width=(sum(self.layers[1:],zero)+self.e).upper()
    @classmethod
    def coord(cls,d,i,m,r):
        v=[C(0)]*tables(d)[0]
        v[0],v[1+i]=C(m),C(r)
        return cls(d,v)
    def __add__(self,b):
        if isinstance(b,Jet):return Jet(self.d,[x+y for x,y in zip(self.v,b.v)],self.e+b.e)
        return Jet(self.d,[self.v[0]+b]+self.v[1:],self.e)
    __radd__=__add__
    def __neg__(self):return Jet(self.d,[-x for x in self.v],self.e)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if not isinstance(b,Jet):return Jet(self.d,[x*b for x in self.v],self.e*abs(b))
        v=[C(0)]*len(self.v)
        for i,j,z in tables(self.d)[2]:v[z]=v[z]+self.v[i]*b.v[j]
        return Jet(self.d,v,dropped(self,b)+self.size*b.e+(b.size+b.e)*self.e)
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,Jet):return self*(C(1)/b)
        return solve(self,b,zero)
    def __rtruediv__(self,b):return (self*0+b)/self
    def sqrt(self):
        g=self.v[0].real-self.width
        assert g>0
        w=[self.v[0].sqrt()]
        for n,row in enumerate(tables(self.d)[3][1:],1):
            w.append((self.v[n]-sum((w[i]*w[j] for i,j in row if i),C(0)))/(2*w[0]))
        y=Jet(self.d,w)
        gap=g.sqrt()+w[0].real-y.width
        assert gap>0
        return y.clean((self.e+dropped(y,y))/gap)
    def clean(self,err):
        return Jet(self.d,[z.mid() for z in self.v],err+sum((z.rad() for z in self.v),zero))
    def reduce(self,d):
        n=tables(d)[0]
        return Jet(d,(self.v+[C(0)]*n)[:n],self.e+sum(self.layers[d+1:],zero))
    def hull(self):
        r=R(0,self.width)
        return self.v[0]+C(r,r)
def solve(a,b,shared):
    # a+u, b-u, with the same unknown u in both.
    den=abs(b.v[0])-b.width-shared
    assert den>0,('singular row',den)
    v=[]
    for z,row in zip(a.v,tables(a.d)[3]):
        v.append((z-sum((v[i]*b.v[j] for i,j in row),C(0)))/b.v[0])
    y=Jet(a.d,v)
    return y.clean((a.e+y.size*b.e+(y+1).size*shared+dropped(y,b))/den)
def hull(z):return z.hull() if isinstance(z,Jet) else C(z)
def leg(e,depth):
    assert abs(hull(e))<R(1)/2
    # Enclose a rank-one Schur complement, with an explicit norm error on the missing half-line.
    h=lambda j:R((j-1)*(j+1))/(4*j*j-1)
    lam=e*0+C(R(2,.5),R(0,.5))
    J=2*depth+1
    diag=[(j*(j+1)+e*(h(j)+h(j+1)), e*e*(h(j+1)*h(j+2))) for j in range(1,J,2)]
    for _ in range(depth+1):
        err=R(0,R(1)/(J*(J+1)-3))
        v=e*0+C(err,err)
        for x,y in diag[:0:-1]:v=1/(x-y*v-lam)
        lam=diag[0][0]-diag[0][1]*v
    return lam
def coeffs(b,u,c,w,depth=7):
    a=(1-c-b*b).sqrt()
    k2=u*u-w*w
    k=k2.sqrt()
    assert hull(k).real>0
    ph=((2-c)*w-a)/(2*b)+w
    t=ph*C(0,-1)
    h=(k2-w*w)/k
    B=2*t+1
    assert hull(B).real>0
    S=b*k*4
    E=2*(t+h)
    F=E*E/4+(ph-2*w)*(ph-2*w)
    V=4*ph*(1+b)*w-(u*(1+b))*(u*(1+b))-leg((1-b*b-c)*k2,depth)+a*w*(2-a*w)-B*(1+h+S/2)
    return B,E,F,S,V
def start(data,N):
    # Direct residual polynomial for the asymptotic ratio t=1-s*x.
    B,E,F,S,V=map(hull,data)
    assert S.real>0
    s=S.sqrt()
    X=R(N).rsqrt()
    A=1+B
    f=abs(A)+abs(B)/N
    g=abs(E)+abs(F)/N
    # D=1+s*x+(E+S)x^2 + x^3 U. Includes sqrt(n/(n+1)) shift.
    u=abs(s)*(f+(1+f/N)/2)+X*abs(V+B)
    d=s.real-X*(abs(E+S)+X*u)
    # |1-s*x| <= 1 on this ray, so the defect divided by x^3 costs at most
    loss=u+abs(s*(E+S))+X*abs(F)
    assert 2*s.real>X*abs(s)**2
    # Exploit |1-s*x| <= 1-y*x in multiplying the input error.
    y=s.real-abs(s)**2*X/2
    for i in range(1,121):
        K=R(i)/4
        low=d-X*K*(1+f/N)
        if low>0 and K*(low+y-X*f)>loss and 2*low>X*(g+f+f*g/N):
            return 1-s*X, K/N
    raise ValueError(('tail',N,d,y,loss))
def patch(idx):
    assert 0<=idx<48
    d=4
    b,u,c=[Jet.coord(d,j,*axes(j,i)) for j,i in enumerate((idx//6,idx%6,0))]
    w=moving(u)+Jet.coord(d,3,0,r0)
    co=coeffs(b,u,c,w)
    B,E,F,S,V=co
    H=F+V+B
    N=36000
    t,rad=start(co,N)
    z=t.mid()-1
    rad=(rad+t.rad()).upper()
    # Row written as W_n/(1+W_n) = (H - n S + alpha W_{n+1})/G_n.
    # Enclose the implicit defect, retaining cancellation in H.
    def disk_center(p):return p.v[0].mid(),(p.width+p.v[0].rad()).upper()
    (b0,db),(e0,de),(f0,df),(s0,ds),(h0,dh)=map(disk_center,(B,E,F,S,H))
    for n in range(N-1,2999,-1):
        al=(n+1)*(n+b0)
        q=h0-n*s0+al*z
        g=n*(n+e0)+f0
        r=dh+n*ds+(n+1)*db*(abs(z)+rad)+abs(al)*rad
        v=n*de+df
        gap=abs(g-q)-r-v
        assert gap>0,('large index',idx,n)
        p=q/(g-q)
        rad=(p.rad()+(abs(1+p)*r+abs(p)*v)/gap).upper()
        z=p.mid()
    cur=Jet(0,[z],rad)
    for top,last,deg in [(2999,500,1),(499,135,2),(134,1,d)]:
        cur=cur.reduce(deg)
        aa,ee,ff,ss,hh=(v.reduce(deg) for v in [B,E,F,S,H])
        for n in range(top,last-1,-1):
            q=hh-n*ss+(n+1)*((aa+n)*cur)
            r=q.e
            q.e=zero
            g=n*(n+ee)+ff
            cur=solve(q,g-q,r)
    det=V+B*(1+cur)
    lin=det.v[4]
    cost=det.e+sum((abs(x) for i,x in enumerate(det.v) if i!=4),zero)
    gap=(abs(lin)-cost).lower()
    assert gap>R('0.01655461'),(idx,lin,cost,gap)
    # Sample the homotopy endpoint independently by argument increments.
    pts=[lin*C((R(j)/8).cos_pi(),(R(j)/8).sin_pi()) for j in range(17)]
    wind=(sum(((y/x).arg() for x,y in zip(pts,pts[1:])),zero)/(2*R.pi())).unique_fmpz()
    assert wind==1
    return f'patch {idx:02d} |linear|={abs(lin).str(10)} rest<={cost.upper().str(10)} gap>={gap.str(12)} winding={wind}'
if __name__=='__main__':
    import os
    from concurrent.futures import ProcessPoolExecutor
    nworkers=int(os.environ.get('KN_JOBS','1'))
    assert 1<=nworkers<=16

    print('python-flint prec',ctx.prec)
    with ProcessPoolExecutor(nworkers) as pool:
        for line in pool.map(patch,map(int,sys.argv[1:]) if sys.argv[1:] else range(48)):print(line,flush=True)
