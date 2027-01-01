"""Check the Einstein lift, the free two-component generator and the cubic square root."""
if not __debug__: raise SystemExit("Use normal Python")
import geometry as z
import check as w
from geometry import D, jet, pv, q, s, L, t, half, P, select
X,Y=jet(4),jet(5)
h=[[X,Y],[Y,-X]]
a=[D(q,i+2)*q**-1 for i in range(2)]
ii=range(2)
for i,l in enumerate([3,1,2,0]):
    c=s*s if l in (0,3) else -z.one
    assert select(z.E[i],l)==c*q**-2*pv(jet(l),2)
for i in ii:
    assert z.base[i+1]==-q*q*pv(sum(D(h[i][j],j+2)+2*t[j]*h[i][j] for j in ii),-1)
assert z.base[0]==q**4*s**-2*pv(sum(
    D(D(h[i][j],i+2),j+2)+2*(t[i]+a[i])*D(h[i][j],j+2)
    +2*(D(t[j],i+2)+2*t[i]*a[j]-a[i]*a[j])*h[i][j]
    for i in ii for j in ii),-2)
assert not z.base[3]
for i,r in enumerate([X,Y]):
    y=[-Y,X][i]
    b=2*L*s*s+sum(8*t[j]*a[j]-4*t[j]**2 for j in ii)
    diag=sum(D(D(r,j+2),j+2)+2*a[j]*D(r,j+2) for j in ii)+b*r
    spin=(t[0]-a[0])*D(y,3)-(t[1]-a[1])*D(y,2)+(t[0]*a[1]-t[1]*a[0])*y
    assert z.free[4+i]==D(r,0)-half*z.g[0][0]*q**-2*pv(r,1)+half*q*q*s**-2*pv(diag+4*spin,-1)
    for j in ii:
        assert z.C[3+i][1+j]==-half*q**-1*s**-2*w.refl(w.rawF)[i][j]
print("PASS pivots, full free lift, generator and Weyl block")
def rotation(v):
    x,y=v
    return [[x,-y],[y,x]]
u,v=w.U
T=z.sub(w.refl(w.d),rotation((half*u,-half*v)))
R=rotation((z.ca,-z.cb))
N=z.dot(T,R)
assert z.first==z.V1 and z.sq==z.V2
assert not z.response[3]
for i in ii:
    for j in ii:
        assert select(z.E[i+1],j+1)==(-q**-2*pv(jet(j+1),2) if i==j else P())
        assert not select(z.E[0],j+1)
    assert z.response[1+i]==12*q*q*s*sum(N[i][j]*pv(jet(4+j),1) for j in ii)
gram=z.dot(list(zip(*N)),N)
for i in ii:
    assert z.V2[4+i]==-72*q*q*sum(gram[i][j]*pv(jet(4+j),3) for j in ii)
print("PASS first mixed metric response, Gram identity and both physical rows before time division")
