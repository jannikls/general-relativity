"""Closed-form evanescent shadow, all sectors.  No input from the d=4+h solver.
 Delta C = sum_{pairings} sum_{J,s} (x12J+x34J)/(8 W) * Q12 Q34 /(M_s <hh>),  x = (sum_mag 1/l)/(sum l) over the three legs of a vertex
 Radial data: T_l=p P_l'' , p=w^2-1.  s=T: t=P_J ; s=V: a_J'=e^{-2phi0}T_J ; s=S: phi=T_J, K=-4P_J'.
 Angular data: exact projections on [J,s] harmonics of SO(3+h), evaluated at rational h, interpolated, d/dh at h=0."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
import sys, itertools
from flint import fmpq, fmpq_mat, fmpq_poly
Q=lambda x:fmpq(x.numerator,x.denominator) if isinstance(x,F) else fmpq(x)
# ---------- radial ----------
def leg(l):  # Legendre polynomial
    a,b=fmpq_poly([1]),fmpq_poly([0,1])
    if l==0: return a
    for n in range(1,l): a,b=b,(fmpq_poly([0,2*n+1])*b-n*a)/(n+1)
    return b
p=fmpq_poly([-1,0,1])
def T(l): return p*leg(l).derivative().derivative()
def tau(l): return T(l)[l]
def integ(f): g=f.integral(); return g(1)-g(-1)
RT=lru_cache(None)(lambda J,a,b: integ(leg(J)*T(a)*T(b)))
RV=lru_cache(None)(lambda J,a,b: integ(T(J)*T(a)*T(b)))
L=lambda l:l*(l+1)
# ---------- polynomials in (zeta,zetabar,z,om=w^2) as dicts ----------
def add(*ps):
    r={}
    for c,q in ps:
        for k,v in q.items():
            t=r.get(k,0)+c*v
            if t==0: r.pop(k,None)
            else: r[k]=t
    return r
def mul(a,b):
    r={}
    for k,v in a.items():
        for q,u in b.items():
            t=tuple(x+y for x,y in zip(k,q)); r[t]=r.get(t,0)+v*u
    return {k:v for k,v in r.items() if v!=0}
def d(q,i):
    r={}
    for k,v in q.items():
        if k[i]: t=list(k); t[i]-=1; r[tuple(t)]=v*k[i]
    return r
def rf(a,n):
    r=fmpq(1)
    for i in range(n): r*=a+i
    return r
def avg(q,h):
    s=fmpq(0)
    for (a,b,c,e),v in q.items():
        if a==b and c%2==0: s+=v*factorial(a)*rf(fmpq(1,2),c//2)*rf(h/2,e)/rf((3+h)/2,a+c//2+e)
    return s
gi=[[0,2,0],[2,0,0],[0,0,1]]           # inverse metric, 3D block
GI=[(0,1,2),(1,0,2),(2,2,1)]
def harm(l,m):
    r={};am=abs(m);c=F(1);b=0
    while am+2*b<=l:
        z=l-am-2*b;r[(b+max(m,0),b+max(-m,0),z,0)]=c;c=-c*z*(z-1)/F(4*(b+1)*(am+b+1));b+=1
    return r
@lru_cache(None)
def tide(t,l,m): # same normalisation as the solver's strictly-3D legs, so that C can be compared directly
    H=harm(l,m);am=abs(m)
    if t=='E':
        n=sum(v*(-1)**(k[2]//2) for k,v in H.items());return {k:Q(v/n) for k,v in H.items()}
    A=[{},{},{}]
    def ad(f,k,v):
        if v: A[f][k]=A[f].get(k,0)+v
    for (a,b,c,_),v in H.items():
        if c: ad(0,(a,b+1,c-1,0),v*F(c,2)); ad(1,(a+1,b,c-1,0),-v*F(c,2))
        if a: ad(0,(a-1,b,c+1,0),-v*a)
        if b: ad(1,(a,b-1,c+1,0),v*b)
        ad(2,(a,b,c,0),v*(a-b))
    n=F(1)
    if (l+am)%2:
        n=F(0)
        def red(ff,a_,b_,c_,v_):
            nonlocal n
            tf,ta,tb=(0,m-1,0) if m>0 else (1,0,-m-1) if m<0 else (0,0,1)
            if ff!=tf: return
            k=ta-a_
            if k<0 or tb-b_!=k or k>c_//2: return
            w=v_
            for i in range(k): w*=F(-(c_//2-i),i+1)
            n+=w
        for f in range(3):
            for (a,b,c,_),v in A[f].items():
                if f==2: red(0,a,b+1,c-1,-v/2); red(1,a+1,b,c-1,-v/2)
                else: red(f,a,b,c,v)
    return [{k:Q(v/n) for k,v in q.items() if v} for q in A]
# ---------- SO(h)-invariant harmonic fields of charge m ----------
# scalar: f(x,om). vector: A_a, A_w=w*al. tensor: h_ab(6), h_aw=w c_a, h_ww'=delta e + w w' f.   index charges: d zeta -> +1 lower index carries -1
IDX=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
chg={0:1,1:-1,2:0}      # charge removed from the coefficient by a lower index (zeta-> +1)
def monos(deg,m):
    r=[]
    if deg<0: return r
    for e in range(deg//2+1):
        for b in range(deg+1):
            a=b+m
            if a<0: continue
            c=deg-a-b-2*e
            if c>=0: r.append((a,b,c,e))
    return r
def lap(q,h):  # D-dim Laplacian on f(x,w^2)
    r=[(4,d(d(q,0),1)),(1,d(d(q,2),2)),(2*h,d(q,3)),(4,mul({(0,0,0,1):fmpq(1)},d(d(q,3),3)))]
    return add(*r)
X=[{(0,1,0,0):fmpq(1,2)},{(1,0,0,0):fmpq(1,2)},{(0,0,1,0):fmpq(1)}]  # x_a lower
Xu=[{(1,0,0,0):fmpq(1)},{(0,1,0,0):fmpq(1)},{(0,0,1,0):fmpq(1)}]     # x^a upper
OM={(0,0,0,1):fmpq(1)}
def lapw(q,h): return add((1,lap(q,h)),(4,d(q,3)))         # Laplacian of w_i q : w_i (lap q + 4 q_om)
@lru_cache(None)
def space(s,J,m):
    if s=='S': comp=[('f',J,m)]
    elif s=='V': comp=[(a,J,m-chg[a]) for a in range(3)]+[('w',J-1,m)]
    else: comp=[((a,b),J,m-chg[a]-chg[b]) for a,b in IDX]+[(('c',a),J-1,m-chg[a]) for a in range(3)]+[('e',J,m),('f',J-2,m)]
    return [(n,k) for n,dg,mm in comp for k in monos(dg,mm)]
def conds(s,J,F_,h):
    """F_: dict component->poly.  returns list of polynomial constraints"""
    g=lambda n:F_.get(n,{})
    if s=='S': return [lap(g('f'),h)]
    if s=='V':
        A=[g(a) for a in range(3)];al=g('w')
        return [lap(A[a],h) for a in range(3)]+[lapw(al,h)]+[
          add(*[(c,d(A[b],a)) for a,b,c in GI],(h,al),(2,mul(OM,d(al,3)))),          # divergence: d_w(w al)=h al+2 om al_om
          add(*[(1,mul(Xu[a],A[a])) for a in range(3)],(1,mul(OM,al)))]
    H=lambda a,b:g((min(a,b),max(a,b)));c=[g(('c',a)) for a in range(3)];e=g('e');f=g('f')
    out=[lap(H(a,b),h) for a,b in IDX]+[lapw(c[a],h) for a in range(3)]
    # h_ww'=delta e + w w' f : laplacian: delta(lap e + 2 f)+ w w'(lap f + 8 f_om)
    out+=[add((1,lap(e,h)),(2,f)),add((1,lap(f,h)),(8,d(f,3)))]
    out.append(add(*[(k,H(a,b)) for a,b,k in GI],(h,e),(1,mul(OM,f))))
    for a in range(3):
        out.append(add(*[(1,mul(Xu[b],H(a,b))) for b in range(3)],(1,mul(OM,c[a]))))
        out.append(add(*[(k,d(H(a,q),b)) for b,q,k in GI],(h,c[a]),(2,mul(OM,d(c[a],3)))))
    out.append(add(*[(1,mul(Xu[a],c[a])) for a in range(3)],(1,e),(1,mul(OM,f))))
    out.append(add(*[(k,d(c[q],b)) for b,q,k in GI],(2,d(e,3)),(h+1,f),(2,mul(OM,d(f,3)))))
    return out
@lru_cache(None)
def basis(s,J,m,h):
    un=space(s,J,m);rows={}
    for i,(n,k) in enumerate(un):
        for ic,q in enumerate(conds(s,J,{n:{k:fmpq(1)}},h)):
            for kk,v in q.items(): rows.setdefault((ic,kk),{})[i]=v
    M=fmpq_mat(len(rows),len(un))
    for r,row in enumerate(rows.values()):
        for i,v in row.items(): M[r,i]=v
    R,rk=M.rref();piv=[];r=0
    for j in range(len(un)):
        if r<rk and R[r,j]==1 and all(R[r,k]==0 for k in range(j)): piv.append(j);r+=1
    out=[]
    for f in [j for j in range(len(un)) if j not in piv]:
        fld={};fld.setdefault(un[f][0],{})[un[f][1]]=fmpq(1)
        for r,j in enumerate(piv):
            if R[r,f]!=0: fld.setdefault(un[j][0],{})[un[j][1]]=-R[r,f]
        out.append(fld)
    return out
def up3(V): return [ {k:2*v for k,v in V[1].items()},{k:2*v for k,v in V[0].items()},V[2]]
def dot3(A,B): return add(*[(c,mul(A[a],B[b])) for a,b,c in GI])
def curl(A): return [[add((1,d(A[b],a)),(-1,d(A[a],b))) for b in range(3)] for a in range(3)]
def FF(F1,F2): return add(*[(c*e,mul(F1[a][b],F2[q][r])) for a,q,c in GI for b,r,e in GI])
def inner(s,A,B,h):
    g=lambda X_,n:X_.get(n,{})
    if s=='S': return avg(mul(g(A,'f'),g(B,'f')),h)
    if s=='V': return avg(add((1,dot3([g(A,a) for a in range(3)],[g(B,a) for a in range(3)])),(1,mul(OM,mul(g(A,'w'),g(B,'w'))))),h)
    H=lambda X_,a,b:g(X_,(min(a,b),max(a,b)))
    t=[(c*e,mul(H(A,a,b),H(B,q,r))) for a,q,c in GI for b,r,e in GI]
    t+=[(2,mul(OM,dot3([g(A,('c',a)) for a in range(3)],[g(B,('c',a)) for a in range(3)])))]
    e1,e2,f1,f2=g(A,'e'),g(B,'e'),g(A,'f'),g(B,'f');om2=mul(OM,OM)
    t+=[(h,mul(e1,e2)),(1,mul(OM,mul(e1,f2))),(1,mul(OM,mul(e2,f1))),(1,mul(om2,mul(f1,f2)))]
    return avg(add(*t),h)
# ---------- vertices: angular functional including the h=0 radial reduction ----------
def vertex(s,J,l1,l2,h,U):
    """legs l=(t,l,m); returns angular functional Q/(radial overlap) for test field U of charge -(m1+m2)"""
    g=lambda n:U.get(n,{})
    if l1[0]=='B' and l2[0]=='E': l1,l2=l2,l1
    a,b=tide(*l1),tide(*l2);La,Lb,LJ=L(l1[1]),L(l2[1]),L(J)
    if s=='T':
        H=lambda i,j:g((min(i,j),max(i,j)))
        Hu=[[add(*[(c*e,H(i,j)) for i,q,c in GI if q==x for j,r,e in GI if r==y]) for y in range(3)] for x in range(3)]
        if l1[0]=='E':
            return 4*avg(add(*[(1,mul(Hu[x][y],mul(d(a,x),d(b,y)))) for x in range(3) for y in range(3)]),h)
        F1,F2=curl(a),curl(b);k=fmpq(LJ-La-Lb,2*La*Lb);n=(l1[1]+1)*(l2[1]+1)
        t=[]
        for x in range(3):
            for y in range(3):
                t.append((-(1-k*n),mul(Hu[x][y],mul(a[x],b[y]))))
                t.append((-k,mul(Hu[x][y],add(*[(c,mul(F1[x][q],F2[y][r])) for q,r,c in GI]))))
        return avg(add(*t),h)
    if s=='V':
        A=[g(i) for i in range(3)];k=fmpq(La-LJ-Lb,LJ*Lb);F2=curl(b)
        # 3D block of dU is enough: the tide has no extra components
        return avg(mul(a,add((4-2*k*(J+1)*(l2[1]+1),dot3(A,b)),(k,FF(curl(A),F2)))),h)
    k=fmpq(LJ-La-Lb,La*Lb);n=(l1[1]+1)*(l2[1]+1)
    return avg(mul(g('f'),add((4-2*k*n,dot3(a,b)),(k,FF(curl(a),curl(b))))),h)
def K(s,J,l1,l2,l3,l4,h):
    m=l1[2]+l2[2];Bp,Bm=basis(s,J,m,h),basis(s,J,-m,h);n=len(Bp)
    if not n: return fmpq(0)
    u=[vertex(s,J,l1,l2,h,x) for x in Bm];v=[vertex(s,J,l3,l4,h,x) for x in Bp]
    if not any(x!=0 for x in u) or not any(x!=0 for x in v): return fmpq(0)
    N=fmpq_mat(n,n,[inner(s,x,y,h) for x in Bp for y in Bm]) # N[a,b]=<h+_a h-_b>
    sol=N.solve(fmpq_mat(n,1,v))                              # sum_b N_ab c_b = <X34 h+_a>
    return sum((u[i]*sol[i,0] for i in range(n)),fmpq(0))
def ratinterp(xs,ys):
    """minimal-degree rational interpolation over Q (extended Euclid), returns N,D"""
    M=fmpq_poly([1])
    for x in xs: M*=fmpq_poly([-x,1])
    f=fmpq_poly([0]);b=fmpq_poly([1]);c=[]
    c=list(ys);n=len(xs)
    for k in range(1,n):
        for i in range(n-1,k-1,-1): c[i]=(c[i]-c[i-1])/(xs[i]-xs[i-k])
    f=fmpq_poly([c[-1]])
    for i in range(n-2,-1,-1): f=f*fmpq_poly([-xs[i],1])+c[i]
    r0,r1,t0,t1=M,f,fmpq_poly([0]),fmpq_poly([1]);best=None
    while r1!=0:
        dg=r1.degree()+t1.degree()
        if best is None or dg<best[0]: best=(dg,r1,t1)
        q,r=divmod(r0,r1);r0,r1,t0,t1=r1,r,t1,t0-q*t1
    return best
NPT=26
def Kp(s,J,l1,l2,l3,l4):
    """K(0) must vanish; return dK/dh at 0"""
    xs=[fmpq(3*k+1,3) for k in range(NPT)];ys=[K(s,J,l1,l2,l3,l4,x) for x in xs]
    if all(y==0 for y in ys): return fmpq(0)
    dg,N,D=ratinterp(xs[:-2],ys[:-2]);assert dg<=len(xs)-4,('degree',dg)
    for x,y in zip(xs[-2:],ys[-2:]): assert N(x)/D(x)==y
    assert N(0)==0 and D(0)!=0,('K(0)!=0',s,J,l1,l2,l3,l4,N(0))
    return N[1]/D[0]
Ms={'T':lambda J:fmpq(1),'V':lambda J:fmpq(2*(L(J)-2)),'S':lambda J:fmpq(8*L(J)*(L(J)-2))}
nrm=lambda q:fmpq(1)/tau(q[1]) if q[0]=='E' else fmpq(q[1]+1)/tau(q[1])
def xfac(s,J,a,b): return Q((sum(F(1,q[1]) for q in (a,b) if q[0]=='B')+(F(1,J) if s=='V' else 0))/F(J+a[1]+b[1]))
def shadow(legs,detail=False):
    W=sum(q[1] for q in legs);out={'T':fmpq(0),'V':fmpq(0),'S':fmpq(0)};det=[]
    for i,j,k,l in ((0,1,2,3),(0,2,1,3),(1,2,0,3)):
        a,b,c,e=legs[i],legs[j],legs[k],legs[l]
        par=[(x[0]=='B')+(y[0]=='B') for x,y in ((a,b),(c,e))]
        if par[0]%2!=par[1]%2: continue
        for s in ('V',) if par[0]%2 else ('T','S'):
            if s=='S' and par!=[2,2]: continue                         # E-E pairs do not source the scalar
            R=RT if s=='T' else RV
            for J in range(2,min(a[1]+b[1],c[1]+e[1])-1):
                if (J+a[1]+b[1])%2 or (J+c[1]+e[1])%2 or abs(a[2]+b[2])>J: continue
                r=R(J,a[1],b[1])*R(J,c[1],e[1])
                if r==0: continue
                kp=Kp(s,J,a,b,c,e)
                if kp==0: continue
                v=(xfac(s,J,a,b)+xfac(s,J,c,e))/(8*W)*r*kp/Ms[s](J)*nrm(a)*nrm(b)*nrm(c)*nrm(e)
                out[s]+=v;det.append(((i,j,k,l),s,J,v))
    return (out,det) if detail else out
def parse(s): return [(x[0],int(x[1]),int(x[2:].rstrip('ND'))) for x in s.split(',')]
if __name__=='__main__':
    for s in sys.argv[1:]:
        o,det=shadow(parse(s),True);print(s,{k:str(v) for k,v in o.items()},[(a,b,c,str(v)) for a,b,c,v in det])
