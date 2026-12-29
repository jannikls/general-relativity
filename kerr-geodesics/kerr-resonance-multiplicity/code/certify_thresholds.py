"""Arb contraction checks for the two boundary systems and local uniqueness."""
if not __debug__: raise RuntimeError("remove -O")
from flint import arb as A,ctx
ctx.prec=620

class Jet:
    # value, first partials, and full (unscaled) second partials
    def __init__(self,x,i=0,j=0,ii=0,ij=0,jj=0):
        self.x,self.i,self.j,self.ii,self.ij,self.jj=map(A,(x,i,j,ii,ij,jj))
    def __iter__(self):return iter((self.x,self.i,self.j,self.ii,self.ij,self.jj))
    def __add__(a,b):
        if not isinstance(b,Jet): b=Jet(b)
        return Jet(*(x+y for x,y in zip(a,b)))
    __radd__=__add__
    def __neg__(a):return Jet(*(-x for x in a))
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,Jet):return Jet(*(x*b for x in a))
        return Jet(a.x*b.x,a.i*b.x+a.x*b.i,a.j*b.x+a.x*b.j,
                   a.ii*b.x+2*a.i*b.i+a.x*b.ii,
                   a.ij*b.x+a.i*b.j+a.j*b.i+a.x*b.ij,
                   a.jj*b.x+2*a.j*b.j+a.x*b.jj)
    __rmul__=__mul__
    def fun(a,f,g,h):
        return Jet(f,g*a.i,g*a.j,g*a.ii+h*a.i*a.i,g*a.ij+h*a.i*a.j,g*a.jj+h*a.j*a.j)
    def inv(a):
        u=1/a.x
        return a.fun(u,-u*u,2*u*u*u)
    def __truediv__(a,b):return a*(b.inv() if isinstance(b,Jet) else 1/A(b))
    def __rtruediv__(a,b):return a.inv()*b
    def sqrt(a):
        u=a.x.sqrt()
        return a.fun(u,1/(2*u),-1/(4*u**3))
    def di(a):return Jet(a.i,a.ii,a.ij)
    def dj(a):return Jet(a.j,a.ij,a.jj)

def hyper(v):
    assert 0<=v.x and v.x<1
    w=A(1)
    h=[]
    for i in range(4):
        def ev(t):return w*t.hypgeom_2f1(A(1)/4+i,A(3)/4+i,1+i)
        h.append(ev(v.x.lower()).union(ev(v.x.upper())))
        w*=A((4*i+1)*(4*i+3))/(16*(i+1))
    return v.fun(*h[:3]),v.fun(*h[1:])

def system(cusp,x,y,extra=0):
    d,p=Jet(x,1),Jet(y,0,1)
    q=Jet(1) if cusp else (2*d-1)/(d*d)
    if extra==2: d,q=Jet(x),Jet(1,1)
    v=1-q
    z=(1-d)*(1-d) if cusp else Jet(0)
    if extra==2:z=1-2*d+d*d*q
    l=1/(1-p)
    H=2*l/(z+2-2*d)
    w=H*z/(l*l)
    E=(1-w).sqrt()
    D=H*d
    J=D+3*l*(1-w*l/2)
    C=H*l/2
    a=(J-w*C).sqrt()-E*C.sqrt()
    L=C.sqrt()+a*E
    delta=1-a*a
    h=delta/(l*l)
    r=p/(d*q)
    T=h/(d*d*q*q)
    N=r*r-T
    m=d*d*q
    j=d*d+(1-m)*(2*d*r+(1-m)*N)
    k=2*z*d*T
    u=1+d*(4*d-2)-3*m+2*r*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+m*(6-4*d+d*d*(4-3*q))))
    B=(3*j*q-1)/2
    f=D/J
    i=w*a*a/J
    ell=f*(3*i/4-Jet(1)/2)
    H0,H1=hyper(v)
    F=B/2+ell+u*q*H1/H0
    U=j*(j*(16+q*(27*q/2-30))+(3*q/2-8)*u+4-3*q)+(16-12*q)*k+u*(Jet(3)/2-u)-Jet(1)/2
    bp=3*q*(j*((4-6*q)*j-2*u+2)+4*k)/2
    M=f*f*(Jet(1)/2-3*i+87*i*i/32)
    G=bp/2+B*ell+M+3*U/16+9*u*u/512
    # This G formula is restricted to the circle. For the fold check use the ODE.
    if extra:
        if cusp:return (delta,F,f.sqrt()/H0)
        Y=q*H1/H0
        return (bp/2+B*ell+M+U*Y+u*u*(Y*Y+q*(Y-Jet(3)/16)/v)).x
    eq=G if cusp else F.dj()*delta.di()-F.di()*delta.dj()
    return (F,eq),dict(a=a.x,E=E.x,L=L.x,nu=f.x.sqrt()/H0.x,
                      d=x,p=y,delta=delta.x,g=l.x,D=D.x,m=l.x/(1-d.x)/(1 if cusp else 2))

def inverse(fs):
    a,b=fs
    det=a.i*b.j-a.j*b.i
    assert not det.contains(0)
    return [(b.j/det,-a.j/det),(-b.i/det,a.i/det)]
def solve(cusp):
    x,y=map(A,(".35204",".08199") if cusp else (".625795",".104976"))
    for _ in range(9):
        fs,_=system(cusp,x,y)
        ii=inverse(fs)
        x,y=[(t-r*fs[0].x-s*fs[1].x).mid() for t,(r,s) in zip((x,y),ii)]
    fs,_=system(cusp,x,y)
    inv=[(r.mid(),s.mid()) for r,s in inverse(fs)]
    rad=A("1e-145")
    pad=A(0,rad)
    (f,g),data=system(cusp,x+pad,y+pad)
    def norm(f,g):
        return sum(
                   abs(int(i==0)-r*f.i-s*g.i)+abs(int(i==1)-r*f.j-s*g.j)
                   for i,(r,s) in enumerate(inv))
    assert norm(f,g)<A(".01")
    assert all(abs(r*fs[0].x+s*fs[1].x)<rad/10 for r,s in inv)
    assert data["delta"]>A(".00655" if cusp else ".0133")
    assert data["g"]>1+data["delta"].sqrt() and data["D"]>0
    assert data["E"]*(data["m"]**2+data["a"]**2)>data["a"]*data["L"]
    assert data["m"]>data["g"] and f.j>0
    assert data["p"]<A(".1173") and data["p"]>A(".075")
    print("CUSP" if cusp else "FOLD")
    print("bits",ctx.prec,"radius 1e-145 norm < 0.01 residual < 1e-146 F_p > 0")
    spin=data["a"]
    nearest=int((spin*10**126+A(1)/2).floor().unique_fmpz())
    decimal="0."+str(nearest).zfill(126)
    assert abs(spin-A(decimal))<A("4e-127")
    print("spin",decimal,"error < 4e-127")
    assert data["delta"] > A(float(".00655" if cusp else ".0133"))
    assert data["p"]<data["d"]*(1 if cusp else (2*data["d"]-1)/data["d"]**2)
    if cusp:
        # independent coordinate derivatives in d,p,q at b=0
        rows=system(True,x+pad,y+pad,1)
        cols=system(True,x+pad,y+pad,2)
        mat=[(a.i,a.j,b.i) for a,b in zip(rows,cols)]
        (i,j,k),(l,m,n),(o,p,q)=mat
        det=i*(m*q-n*p)-j*(l*q-n*o)+k*(l*p-m*o)
        assert not det.contains(0)
        print("det(delta,F,nu)",det.str(15))
        assert A(".99344")<1-data["delta"]<A(".99345")
        assert 4<1+2/(1-data["d"])<5
    else:
        G=system(False,x+pad,y+pad,1)
        assert G>0
        print("D*dF/dQ",G.str(15))
    for name,val in data.items():
        assert val.rad()<A("1e-136")
        print(name,val.str(126))
    # Tile the entire terminal rectangle to bound the same preconditioned Jacobian.
    xc,yc,rx,ry=map(A,(".352",".082",".00051",".00051") if cusp else
                       (".6258",".104975",".000101",".000076"))
    print("rectangle",*(v.str(12) for v in (xc-rx,xc+rx,yc-ry,yc+ry)), "norm < 0.95")
    dd,pp=xc+A(0,rx),yc+A(0,ry)
    l=1/(1-pp)
    z=(1-dd)**2 if cusp else A(0)
    K=2*l/(z+2-2*dd)
    w=K*z/l**2
    J=K*dd+3*l*(1-w*l/2)
    C=K*l/2
    assert J>C and J-w*C>2
    print("J > C and J-wC > 2")
    assert abs(x-xc)+rad<rx and abs(y-yc)+rad<ry
    def check(cx,cy,h,k,level):
        (f,g),_=system(cusp,cx+A(0,h),cy+A(0,k))
        if norm(f,g)<A(".95"):return 1
        assert level<14
        return sum(check(cx+i*h/2,cy+j*k/2,h/2,k/2,level+1) for i in (-1,1) for j in (-1,1))
    print("injectivity tiles",check(xc,yc,rx,ry,0),flush=True)
if __name__=="__main__":
    solve(False)
    solve(True)
