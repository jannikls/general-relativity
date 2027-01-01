"""Direct Palatini variation in six coordinates (t,s,q,y1,y2,time), phi=-i q.
Every operation is in Q(t,s) with the common Fourier factor suppressed."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from field import *
import json,platform
from itertools import product
from functools import lru_cache as memo
t,s=x,y
d=t-s
g=[(t+1)*(1-s)**2*(-s)/(t-1)/d**3,
   (1-s)*(t+1)**2*t/(-1-s)/d**3,
   4*(t+1)**2*t*(1-s)**2*s/d**4,
   (1+s)*t/((t+1)*s),(t-1)*s/(t*(s-1)),Fr(-1)]
ids=range(6)
def deriv(f,a,m=0):
    return f.diff(a) if a<2 else f*m if a==2 and m else zero
@memo(None)
def gam(c,a,b):
    return ((deriv(g[c],b) if c==a else zero)+(deriv(g[c],a) if c==b else zero)
           -(deriv(g[a],c) if a==b else zero))/(2*g[c])
def ric(V,m,linear):
    def prod(i,j):
        return V(*i)*gam(*j)+gam(*i)*V(*j) if linear else gam(*i)*gam(*j)
    return {(a,b):sum(deriv(V(c,a,b),c,m)-deriv(V(c,a,c),b,m)+sum(
        prod((c,c,k),(k,a,b))-prod((c,b,k),(k,a,c)) for k in ids) for c in ids)
        for a,b in product(ids,repeat=2)}
def delta(h,m):
    @memo(None)
    def V(c,a,b):
        lower=(deriv(h[c,b],a,m)+deriv(h[c,a],b,m)-deriv(h[a,b],c,m))/2
        return (lower-sum(h[c,k]*gam(k,a,b) for k in ids))/g[c]
    R=ric(V,m,True)
    scalar=sum(R[j,j]/g[j] for j in ids)
    E={(a,b):z-(scalar*g[a]/2 if a==b else zero) for (a,b),z in R.items()}
    return R,E
def make(diag,cross=zero):
    return {(a,b):g[a]*diag[a] if a==b else cross if {a,b}=={0,1} else zero for a,b in product(ids,repeat=2)}
print("worker",platform.machine(),'Ricci and Einstein, rational function field')
assert not any(ric(gam,0,False).values())
print('background Ricci zero 36/36')
B=g[3]*g[4]
for j,k in enumerate([1,0,2]): assert B*g[j]==(B*g[k]).flip()
for j in (3,4): assert g[j]*g[j].flip()==1
n=(t**3*s**3-(t**3*s+t*s**3)/2-t**2*s**2+(t*t+s*s+4*t*s)/6)/d**4
H=lambda a: (([t,s][a]**3-[t,s][a])*(n/d).diff(a)).diff(a)
assert H(0)==H(1) and n==n.flip()
modes=[('L',make([-2*n/3]*5+[2*n]))]
P=[]
for i,src in enumerate(json.load(open('data/sol22_-1_0_1.json'))[:2]):
    p=[sum((t**a*s**b*Q(u,v) for k,a,b,u,v in src if k==j),zero) for j in range(8)]
    assert not p[6] and not p[7]
    P.append(p)
    assert not (p[0]-p[4]).a.subs({0:1}) and not (p[1]-p[3]).a.subs({1:-1})
    modes.append(('AB'[i],make([z/d**4 for z in p[:5]]+[zero],p[5]/d**8)))
assert P[0][3].a[3,3]*P[1][4].a[3,3]-P[1][3].a[3,3]*P[0][4].a[3,3]==Q(-2,3)
# Nonzero leading determinant. Equal-circle correction for a unit lapse n:
# (1,-1) * 2/3 + (0,-2/3) * (-2) = (2/3,2/3).
pure={ij:modes[0][1][ij]+modes[1][1][ij]*Q(2,3)-2*modes[2][1][ij] for ij in modes[0][1]}
modes.append(('electric',pure))
for label,h in modes:
    a=[h[j,j]/g[j] for j in ids]
    U=a[3]+a[4]+a[5]
    assert all(z==z.flip() for z in a[3:])
    for j,k in enumerate([1,0,2]): assert a[j]+U==-(a[k]+U).flip()
    assert h[0,1]*B==-(h[0,1]*B).flip()
    for m in (-2,2):
        dr,de=delta(h,m)
        assert not any(dr.values()) and not any(de.values())
        print(label,m,'deltaRic 36/36 zero, deltaEinstein 36/36 zero; reduced parity PASS')
# Angular gauge repair. A constant m=2 relative phi-phi term is not a
# smooth tensor on the axis. Cancel it with 2 m xi^q = -C (t+s)/(t-s).
for label,h in modes:
    a=[h[j,j]/g[j] for j in ids]
    poly=[(z*d**4) for z in a]
    assert all(z.b==one for z in poly)
    C=poly[2].a[4,0]
    assert C==-poly[2].a[0,4]
    for j in (3,4,5): assert all(u<=3 for u in poly[j].a.degrees())
    for i in [0,1]:
        assert poly[i].a.degrees()[i]<=3 and poly[1-i].a.degrees()[i]<=3
        # The spin-4 obstruction after subtracting the constant is the
        # coefficient of the inverse first power of the large variable.
        r=(poly[i]-poly[2]+(-1)**i*C*d**4).a
        assert r.degrees()[i]<=2
    assert (h[0,1]*d**8).b==one and all(u<=5 for u in (h[0,1]*d**8).a.degrees())
    for m in (-2,2):
        H=-(t+s)*C/d
        corrected=dict(h)
        corrected[2,2]+=g[2]*H
        for j in (0,1): corrected[j,2]=corrected[2,j]=g[2]*H.diff(j)/(2*m)
        assert H.flip()==-H and B*corrected[0,2]==-(B*corrected[1,2]).flip()
        dr,de=delta(corrected,m)
        assert not any(dr.values()) and not any(de.values())
        print(label,m,'axis gauge C',C,'spin conditions, parity, 36 Ricci + 36 Einstein PASS')
bad=dict(pure); bad[5,5]+=1/d**4
r,e=delta(bad,2)
assert any(e.values())
print('mutation of lapse detected, nonzero Einstein entries',sum(map(bool,e.values())))
