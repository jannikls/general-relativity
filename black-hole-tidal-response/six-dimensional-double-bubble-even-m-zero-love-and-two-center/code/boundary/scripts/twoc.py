"""Generic charge elimination over Q(x,y), x,y real projective coordinates on the two rank-one orbits.
Uses the supplied 7-dimensional Chevalley representation and Laurent Poisson utility.
No sample points and no fitted coefficients enter the solve."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from field import *
import g2 as g,poiss as L,platform
from functools import lru_cache
from math import comb
from itertools import product
print("worker", 'symbolic Q(x,y) elimination')
def coeff(A): return {i:v for i,v in enumerate(g.co(A)) if v}
basis=g.Bas
C={(i,j):coeff(g.br(a,b)) for i,a in enumerate(basis) for j,b in enumerate(basis)}
mass=[g.tr(b,g.hp)/8 for b in basis]
# Sparse vector in g2, with coefficients affine in ten unknowns (slot -1 means constant).
class V(dict):
    def push(s,k,z):
        if z:
            v=s.get(k,zero)+z
            if v: s[k]=v
            elif k in s: del s[k]
    def __add__(s,t):
        u=V(s)
        for k,z in t.items(): u.push(k,z)
        return u
    def __sub__(s,t): return s+t*(-1)
    def __mul__(s,z): return V({k:v*z for k,v in s.items()}) if z else V()
    def __truediv__(s,z): return s*Q(1,z)
    def __matmul__(s,t):
        u=V()
        for (r,i),a in s.items():
            assert r==-1
            for (q,j),b in t.items():
                if C[i,j]:
                    ab=a*b
                    for k,v in C[i,j].items(): u.push((q,k),ab*v)
        return u
    def slot(s,r): return V({(r,i):a for (j,i),a in s.items() if j==-1})
    def at(s,i): return s.get((-1,i),zero)
    def M(s): return sum((s.at(i)*z for i,z in enumerate(mass) if z),zero)
    def ev(s,sol):
        u=V()
        for (j,i),a in s.items(): u.push((-1,i),a if j==-1 else a*sol[j])
        return u
def vec(A): return V({(-1,i):Fr(a) for i,a in coeff(A).items()})
k0,k1,k2,k3,k4,k5=g.kk
ideals=[[6*k1+k3,2*k2+k4,-2*k0+k5],[3*(-2*k1+k3),-6*k2+k4,6*k0+k5]]
def eigen(A):
    B=g.pp[0]; a=g.br(A,g.br(A,B)); z=g.co(a)[0]
    return z if all(g.br(A,g.br(A,q))==z*q for q in g.pp) else None
if not eigen(ideals[0][0]): ideals.reverse()
A,J=ideals
h=A[0]*Q(1,int(eigen(A[0]).sqrt()))
up=lambda b:(b+g.br(h,b))*Q(1,2)
assert all(g.br(h,g.br(h,b))==b for b in g.pp)
Yp,Ym=vec(up(g.hp)),vec(g.hp-up(g.hp))
F=vec(next(b for b in (A[1]+A[2],A[1]-A[2]) if g.br(h,b)==-2*b))
K=list(map(vec,[h]+J))
e,f=J[1]+J[2],J[1]-J[2]
Z=g.fmpq_mat(7,7)
v=next(w for b in g.pp if (w:=g.br(e,g.br(e,g.br(e,up(b)))))!=Z)
assert v*v==Z and g.br(e,v)==Z
def rank(u):
    r=vec(v); q=v
    for j in range(1,4):
        q=g.br(f,q)
        r=r+vec(q)*(u**j/[1,8,128,3072][j])
    assert g.br(f,q)==Z
    return r
a,b=rank(x),rank(y)
pair=(a@b).at(13)
G=[a*(2*b.at(13)/pair),b*(-2*a.at(13)/pair)]
U,W=G; Z12=U@W
assert not U.at(13)+Z12.at(13)/2 and not (U+W).at(13)
m1,m2=U.M(),W.M(); M=m1+m2; D=1/M; z0=(m1-m2)/(2*M)
n=U.at(13)*Q(3)/g.co(g.pp[7])[13]
T=(x-y)/(1+x*y); p=-T*n/M
assert T*T==3*D/(4+D)
assert m1*m2/M**2==p*(3*p+2*D-1)*(4+D)/(9*D)
print('D =',D,'p =',p,'M =',M,'mass relation PASS')
def tr(A,B):
    return sum((a*b*g.tr(basis[i],basis[j]) for (_,i),a in A.items() for (_,j),b in B.items() if g.tr(basis[i],basis[j])),zero)
B1,B2,BZ=tr(U,Ym),tr(W,Ym),tr(Z12,F)
dp=B1*(1-2*z0)/BZ
assert B2*(-1-2*z0)+dp*BZ==0
phi=[F.slot(0),F.slot(0)+F*dp]
dz=[U.slot(1)*(m2/M),W.slot(1)*(-m1/M)]
# Agreement of the full quartic with the highest-grade minor of exp(u U+v W).
def invariant():
    ids=[i for i in range(7) if g.hp[i,i]==1]
    def mat(q):
        return {(i,j):sum((z*basis[k][i,j] for (_,k),z in q.items() if basis[k][i,j]),zero) for i,j in product(range(7),repeat=2)}
    A,B=map(mat,G)
    mul=lambda a,b:{(i,j):sum((a[i,k]*b[k,j] for k in range(7) if a[i,k] and b[k,j]),zero) for i,j in product(range(7),repeat=2)}
    assert not any(mul(A,A).values()) and not any(mul(B,B).values())
    AB,BA=mul(A,B),mul(B,A)
    assert not any(mul(AB,A).values()) and not any(mul(BA,B).values())
    def entry(i,j):
        return {(0,0):Fr(int(i==j)),(1,0):A[i,j],(0,1):B[i,j],(1,1):(AB[i,j]+BA[i,j])/2}
    i,j=ids
    val=L.lin((1,L.mul(entry(i,i),entry(j,j))),(-1,L.mul(entry(i,j),entry(j,i))))
    E=4*p*(4+D)*M**2+16*n**2
    assert val=={(0,0):Fr(1),(1,0):4*m1,(0,1):4*m2,(1,1):E-8*n**2,(2,0):-4*n**2,(0,2):-4*n**2,(2,2):-4*n**2,(1,2):8*n**2,(2,1):8*n**2},val
invariant()
print('rank one, force balance, G2 quartic determinant PASS')
# Project (1 - 2 u c + u^2)^(a/2) at u^k into the monomial c basis.
@lru_cache(None)
def binom(a,k):
    out={}
    for j in range((k+1)//2,k+1):
        q=Q(1)
        for i in range(j): q*=Q(a-2*i,2*i+2)
        out[2*j-k]=q*comb(j,k-j)*(-2)**(2*j-k)
    return out
def leg(k,l):
    if k<l or (k+l)%2: return Q(0)
    return [Q(1,k+1),Q(3,k+2),Q(5*k,(k+1)*(k+3))][l]
@lru_cache(None)
def moment(a,b,r,l,cen):
    if cen>=0:
        if cen==1: a,b=b,a
        k=r-a
        if k<0: return zero
        return Fr(sum(v*leg(i,l) for i,v in binom(b,k).items())*(2*cen-1)**k)
    k=a+b-r
    z=zero
    for j in range(k+1):
        val=sum(v*w*leg(i+h,l) for i,v in binom(a,j).items() for h,w in binom(b,k-j).items())
        if val: z+=(Q(1,2)-z0)**j*(-z0-Q(1,2))**(k-j)*val
    return z
def project(terms,r,l,cen=-1):
    out=V()
    for P,q in terms:
        val=sum((moment(a,b,r,l,cen)*Q(str(c)) for (a,b),c in P.items()),zero)
        if val: out=out+q*val
    return out
# z and the quadratic tide are about the midpoint before translation.
base=[(L.A2,Fr(1)),(L.z,-2*z0),(L.one,z0**2)]
minus=[(a,Ym*b) for a,b in base]+[(L.u,U@phi[0]),(L.v,W@phi[1])]
plus=[(a,Yp*b) for a,b in base]
for nm,(P,q) in zip(('A','z','1','u','v'),minus):
    for name,obj in [('uu',U@(U@q)),('vv',W@(W@q)),('uv',U@(W@q)+W@(U@q)),('w',Z12@q)]:
        src=L.src[nm,name]
        if src:
            aux=L.solve(src,par=sum(next(iter(src)))%2)
            assert L.lin((1,L.lap(aux)),(-1,src))=={}
            plus.append((aux,obj/4))
assert project(plus,2,2)==Yp
plus.append((L.z,project(plus,1,1)*(-1)))
plus.append((L.one,project(plus,0,0)*(-1)))
print('Laurent sources and outer normalization PASS')
eq=[]
def impose(q,idx=range(14)):
    for i in idx:
        row=[q.get((j,i),zero) for j in [*range(10),-1]]
        if any(row): eq.append(row)
local=[]
for i in range(2):
    a,b=G[i],G[1-i]; f0=phi[i]
    xm=(project(minus,0,0,i)-b@f0)/2
    xi=sum((j.slot(2+4*i+r) for r,j in enumerate(K)),V())
    def perm(a,b): return (a@(a@(b@f0))+a@(b@(a@f0))+b@(a@(a@f0)))/24
    impose(project(plus,-3,0,i))
    impose(project(plus,-2,0,i)-(a@(a@xm))/4-perm(a,b))
    # Solve dipole and monopole slots triangularly.
    dip=[{(-3,2):Q(1,2),(-1,0):Q(-1,2),(-3,0):Q(-1,2)},
         {(2,-3):Q(-1,2),(0,-1):Q(1,2),(0,-3):Q(1,2)}][i]
    plus.append((dip,dz[i]-project(plus,-2,1,i)))
    residue=a@xi+(a@(b@xm)+b@(a@xm))/4+perm(b,a)
    plus.append(([L.u,L.v][i],residue-project(plus,-1,0,i)))
    local.append((xi,xm,residue))
for i,(xi,xm,res) in enumerate(local):
    a,b=G[i],G[1-i]; f0=phi[i]
    assert project(plus,-1,0,i)==res and project(plus,-2,1,i)==dz[i]
    grad=b.slot(1)*([-m2/M,-m1/M][i])
    xp=(project(plus,0,0,i)-b@xi-(b@(b@xm))/4-(b@(b@(b@f0)))/24+grad)/2
    impose((a+(a@b)/2)@(xi+xm+xp+f0),range(9,14))
assert not project(plus,1,1) and not project(plus,0,0)
print('nontrivial rows',len(eq),'unknowns 10')
# RREF on the reduced charge constraints, with simultaneous annihilation tests on every row.
rows=[row[:] for row in eq]; piv=[]; det=Fr(1)
import sys
oi=[2,3,4,5]
if len(sys.argv)>1: oi=[int(a) for a in sys.argv[1]]
for j in oi+[a+4 for a in oi]+[0,1]:
    choices=[i for i in range(len(piv),len(rows)) if rows[i][j]]
    if not choices: continue
    if len(sys.argv)>2:
        axis=int(sys.argv[2])
        r=min(choices,key=lambda i:(not bool(rows[i][j].a.subs({axis:0})),len(rows[i][j].a)))
    else:
        r=min(choices,key=lambda i:len(rows[i][j].a)+len(rows[i][j].b))
    k=len(piv); rows[r],rows[k]=rows[k],rows[r]; a=rows[k][j]; det*=a
    rows[k]=[v/a if v else zero for v in rows[k]]
    for i,row in enumerate(rows):
        if i!=k and row[j]:
            rows[i]=[v-row[j]*w if w else v for v,w in zip(row,rows[k])]
    piv.append(j)
    print('pivot',j,'degree',a.a.degrees(),a.b.degrees())
assert not any(map(any,rows[len(piv):]))
print('minor numerator factors',det.a.factor(),'denominator factors',det.b.factor())
sol=[zero]*10
for i,j in enumerate(piv): sol[j]=-rows[i][-1]
assert all(sum((u*v for u,v in zip(row,sol+[Fr(1)])),zero)==0 for row in eq)
obs=project(plus+minus,-3,2)
for j in set(range(10))-set(piv):
    v=[zero]*10; v[j]=Fr(1)
    for i,k in enumerate(piv): v[k]=-rows[i][j]
    assert not v[0] and not v[1] and obs.ev(v).M()==obs.ev([zero]*10).M()
    assert all(q.ev(v)==q.ev([zero]*10) for P,q in plus+minus)
print('free slots',sorted(set(range(10))-set(piv)),'charge system consistent; response unique')
# Only now introduce the proposed formulas.
dd=p*(4+D)*(p+2*D+5)/(6*D)+2*(2*D**3+15*D**2+24*D+2)/(27*D)
assert sol[1]==dd
response=obs.ev(sol).M()/M**5
poly=27*(7*D-16)*(4+D)*p**2*(p-2*(1-2*D)/3)+3*(44*D**4+140*D**3-159*D**2+320*D-64)*p+2*D*(16*D**4+112*D**3+105*D**2+91*D-26)
print('response bidegrees',response.a.degrees(),response.b.degrees())
assert response==D*(4+D)*p*poly/486
print('k2 and displacement residuals in Q(x,y) identically ZERO')
