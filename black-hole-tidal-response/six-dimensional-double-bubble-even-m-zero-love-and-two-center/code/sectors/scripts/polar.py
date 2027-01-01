"""Indicial algebra for the bottom two images, exact in angle and rod ratio."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as S
from time import time
z,n,L,h=S.symbols('z n L h')
k=4*n+1
d=2*n-3
A=3*n-1
red=S.cancel
def dt(p):return red(S.diff(p,z)+(A/z-k/(z-1))*p)
def ds(p,j):return red(j*p-z*dt(p))
def coeff(p):
    u=S.Poly(p,h)
    return [u.nth(i) for i in range(3)]
def solve(r,bs):
    x=S.symbols('a:'+str(len(bs)))
    M=red(r+sum(v*b for v,b in zip(x,bs)))
    res=S.solve(S.Poly(S.fraction(M)[0],z).all_coeffs(),x,dict=True)[0]
    return [S.factor(res[t]) for t in x]
def sector(i):
    x,y,u=[(L,0,-1),(-1,L,0),(0,-1,L)][i]
    S1=lambda w:(w-h*x)*(w-h*u)
    P=lambda w:S1(w)*(w-h*y)
    B=lambda w:S1(w)+2*(w-h*y)*(2*w-h*x-h*u)
    PolyLeft,B1,PolyRight,B2=map(coeff,[P(z),B(z),P(1),B(1)])
    def act(p,j,r,T=False):
        a=PolyLeft[r]*dt(dt(p))+B1[r]*dt(p)
        b=PolyRight[r]*ds(ds(p,j),j-1)+B2[r]*ds(p,j)
        if r==0:a+=(4-n*n)*z*p; b+=(4-n*n)*p
        return red(a if T else a-b)
    R=[S.Integer(1)]
    for j,bs in enumerate([[1+1/z],[1+1/z**2,1/z]],1):
        err=sum(act(R[j-i],d-j+i,i) for i in range(1,j+1))
        v=solve(err,[act(b,d-j,0) for b in bs])
        R.append(red(sum(b*w for b,w in zip(bs,v))))
        assert red(err+act(R[-1],d-j,0))==0
    print('sector',i,'first and second corrections',S.factor(R[1]),S.factor(R[2]))
    V=[red(sum(act(R[j-r],d-j+r,r,True) for r in range(j+1))/(k*(2*n+1))) for j in range(3)]
    assert red(V[0]-z*(z+1)/(z-1)**2)==0
    X=z*(2*x-y-u)*h-(z+1)*(x*y+x*u-2*y*u)*h**2
    Y=z*(x+y-2*u)*h-(z+1)*(2*x*y-x*u-y*u)*h**2
    f,g=coeff(S1(1)*P(z)),coeff(S1(z)*P(1))
    def actT(r,j,ord):
        ft,fs=dt(r),ds(r,j)
        a=f[ord]*ft-g[ord]*fs
        b=a-(z-1)*coeff(X)[ord]*r/2
        c=a+(z-1)*coeff(Y)[ord]*r/2
        return S.Matrix([b,c,-b-c])
    def image(p,j,r):
        b=sum((actT(p[r-q],j-r+q,q) for q in range(r+1)),S.zeros(3,1))
        return S.Matrix([b[(-i)%3],b[(1-i)%3]]).applyfunc(red)
    return [image(R,d,j) for j in range(2)],[image(V,d+1,j) for j in range(3)]
rs=[sector(i) for i in range(3)]
def total(which,order):return sum((a[which][order] for a in rs),S.zeros(2,1)).applyfunc(red)
assert total(0,0).is_zero_matrix and total(1,0).is_zero_matrix
P=total(0,1).applyfunc(lambda p:S.factor(p/(z*(z-1))))
R0=S.Matrix.hstack(*[a[0][0] for a in rs[:2]])
RLeft=S.Matrix.hstack(*[a[0][1] for a in rs[:2]])
w=(R0.inv()*total(1,1)).applyfunc(S.factor)
assert not w.has(z)
Q=(total(1,2)-RLeft*w).applyfunc(lambda p:S.factor(p/(z*(z-1))))
assert not P.has(z) and not Q.has(z)
det=S.factor(S.Matrix.hstack(P,Q).det())
print('P',P,'w',w,'Q',Q,'determinant',det)
assert red(det-3*L*(L+1)*(n-1)*(2*n-1)**2/(4*k))==0
