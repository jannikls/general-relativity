"""Real rational coefficients in the continued chart. Independent local
gauge a_x=0, a_z=0 on the central x-slice, a_w=0 on its central z-line."""
from four import *
from itertools import combinations_with_replacement
# Coordinates for truncated Taylor algebra: mask + 4*(dx + 3*dz + 9*dw).
dirs=(4,12,36)
orders=(0,4,12,36,8,16,40,24,48,72)
degree={o+i:n for n,row in enumerate((orders[:1],orders[1:4],orders[4:])) for o in row for i in range(4)}
class Jet(dict):
    def __init__(self,val=0):
        if isinstance(val,dict):super().__init__((i,v) for i,v in val.items() if v)
        elif val:self[0]=Q(val)
    def __add__(a,b):
        if not isinstance(b,Jet):b=Jet(b)
        r=a.copy()
        for j,v in b.items():r[j]=r.get(j,0)+v
        return Jet(r)
    __radd__=__add__
    def __neg__(a):return Jet({i:-x for i,x in a.items()})
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,Jet):return Jet({i:x*b for i,x in a.items()})
        if len(a)>len(b):return b*a
        r={}
        for i,x in a.items():
            for j,y in b.items():
                if not i&j&3 and degree[i]+degree[j]<=2:
                    r[i+j]=r.get(i+j,0)+x*y
        return Jet(r)
    __rmul__=__mul__
    def getjet(a,n):
        return Jet({i:v for i,v in a.items() if degree[i]<=n})
    def partial(a,axis):
        if axis==3:return Jet()
        d=dirs[axis]
        return Jet({i-d:x*((i//d)%3) for i,x in a.items() if (i//d)%3})
    def integrate(a,axis):
        d=dirs[axis]
        return Jet({i+d:x/((i//d)%3+1) for i,x in a.items() if degree[i]<2})
    def inv(a):
        u=1/a[0];b=1-a*u
        return (1+b+b*b+b*b*b+b*b*b*b)*u
def local(a,b,x,z,sn,noax=False):
    assert z*z+sn*sn==1
    dx,dz,dw=[Jet({j:Q(1)}) for j in dirs]
    R=dx+x;Z=dz+z;P0=R*R-1;D0=1-Z*Z
    sin=Jet(sn)-dz*(z/sn)-dz*dz*(1/(2*sn**3))
    def px(f,u,du):return Jet(f(u))+du*d(f)(u)+du*du*(d(d(f))(u)/2)
    def sph(y,curl=0):
        l,m=y;u=abs(m);F=ang(y)
        g=px(F,z,dz)
        if curl:g=px(d(F),z,dz)-Z*u*D0.inv()*g
        g=g*(1+dw*m+dw*dw*Q(m*m,2))
        for _ in range(u):g=g*sin
        return g
    f=k=s=H=vz=vw=Jet()
    for mask,label in enumerate((a,b),1):
        angle=sph(mode(label))*Jet({mask:Q(1)})
        u,v,w=linear(label)
        f=f+px(u,x,dx)*angle;k=k+px(v,x,dx)*angle;s=s+px(w,x,dx)*angle
    for y,(u,v,h,w,V0) in pairs(a,b).items():
        alpha=Jet({3:Q(1)});an=sph(y)*alpha
        f=f+px(u,x,dx)*an;k=k+px(v,x,dx)*an;H=H+px(h,x,dx)*an;s=s+px(w,x,dx)*an
        if not noax and V0:
            vz=vz-px(V0,x,dx)*an*y[1];vw=vw+px(V0,x,dx)*sph(y,1)*alpha
    # Schwarzschild lapse times the nilpotent factor.
    lapse=(R-1)*(R+1).inv()*(1+2*f+2*f*f-2*s*s)
    im=lapse.inv();chi=2*s*lapse
    Y=[P0*(1+k-H*Q(1,2)),D0*(1+H*Q(1,2)),-D0.inv()*(1+H*Q(1,2))]
    F=[(im*im*Y[i]*chi.partial(i)).getjet(1) for i in range(3)]
    assert not sum((F[i].partial(i) for i in range(3)),Jet())
    a2=F[2].integrate(0)
    a3=(-F[1]).integrate(0)+Jet({i:v for i,v in F[0].items() if i//4%3==0}).integrate(1)
    assert a3.partial(1)-a2.partial(2)==F[0]
    A=[Jet(),a2,a3,Jet(-1)]
    q=P0*(1+k)
    g=[[lapse*A[i]*A[j] for j in range(4)] for i in range(4)]
    for i,j,c in ((0,0,1+H),(1,1,q*D0.inv()),(2,2,-q*D0),(0,1,vz*D0.inv()),(0,2,-vw*D0)):
        g[i][j]=g[j][i]=g[i][j]+im*c
    return g
def ricci(g):
    # Differentiate the Christoffel symbols by using the first jet of
    # the inverse metric, retaining both external amplitude directions.
    I=range(4)
    h=[[u.getjet(1) for u in row] for row in g]
    inv=[[Jet(int(i==j)) for j in I] for i in I]
    for j in I:
        q=h[j][j].inv().getjet(1)
        for M in (h,inv):M[j]=[(q*u).getjet(1) for u in M[j]]
        for i in I:
            if i==j:continue
            u=h[i][j]
            if u:
                for M in (h,inv):M[i]=[(a-u*b).getjet(1) for a,b in zip(M[i],M[j])]
    gamma={}
    for i,j in combinations_with_replacement(I,2):
        v=[(g[i][l].partial(j)+g[j][l].partial(i)-g[i][j].partial(l))*Q(1,2) for l in I]
        for k in I:gamma[k,i,j]=gamma[k,j,i]=sum((x*y for x,y in zip(inv[k],v)),Jet()).getjet(1)
    G={a:v.getjet(0) for a,v in gamma.items()}
    bad={}
    for i,j in combinations_with_replacement(I,2):
        r=Jet()
        for k in I:
            r+=gamma[k,i,j].partial(k)-gamma[k,i,k].partial(j)
            for l in I:r+=G[k,i,j]*G[l,k,l]-G[l,i,k]*G[k,j,l]
        if r:bad[str((i,j))]=str(r)
    return bad
def sample():
    pts=[(Q(11,4),Q(5,13),Q(12,13)),(Q(17,7),Q(-8,17),Q(15,17))]
    labels=[s+str(l)+str(m) for s in 'EB' for l in range(2,5) for m in range(-l,l+1)]
    count=0
    for a,b in combinations_with_replacement(labels,2):
        for pt in pts:
            err=ricci(local(a,b,*pt))
            assert not err,(a,b,pt,err)
        count+=1
    witness=ricci(local('E22','E31',*pts[0],True))
    assert witness
    return dict(pairs=count,points=[list(map(str,t)) for t in pts],axialFault=witness)
