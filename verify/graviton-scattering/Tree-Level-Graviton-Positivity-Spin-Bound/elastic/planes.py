"""Exact duals, threshold elimination and the one-mass comparison."""
from fractions import Fraction as Q
import re,ast
from math import comb,factorial,lcm
from pathlib import Path
if not __debug__:
    raise SystemExit('Optimization flags disable certificate checks')
here=Path(__file__).resolve().parent

def build(n,channel,coeff):
    # Rows are x^d, columns are L^k. Clear (n!)^2 after rational multipliers.
    assert len(coeff)==(n+1)**2//4+1 and coeff[1]==1
    den=lcm(*(q.denominator for q in coeff))
    b,ex,*lm=[int(den*q) for q in coeff]
    lam=iter(lm)
    # First collect the coefficients multiplying each Jacobi derivative d_k.
    R=[[b],[0 if channel=='A' else -ex,ex]]
    for d in range(2,n+1):
        row=[0]*(d+1)
        for i in range((d+1)//2):
            j=d-i
            z=next(lam)
            if channel=='B':
                row[j]+=z
                row[i]-=z
            else:
                for k in range(j+1):
                    row[k]+=z*(-1)**(d-k)*(comb(d-k,i)-comb(d-k,j))
        R.append(row)
    # d_k = prod_{m<k}(L-(m+ell)(m+ell+1))/(k!)^2
    ell=0 if channel=='A' else 4
    out=[[0]*(d+1) for d in range(n+1)]
    poly=[1]
    for k in range(n+1):
        scale=(factorial(n)//factorial(k))**2
        for d in range(k,n+1):
            t=scale*R[d][k]
            for i,c in enumerate(poly):out[d][i]+=t*c
        a=(ell+k)*(ell+k+1)
        poly=[c-a*r for c,r in zip([0]+poly,poly+[0])]
    return out

def control(v):
    # Power basis to degree-n Bernstein controls, retaining a common factor n!
    n=len(v)-1
    t=[c*factorial(j)*factorial(n-j) for j,c in enumerate(v)]
    return [sum(comb(i,j)*t[j] for j in range(i+1)) for i in range(n+1)]

def halve(v):
    # de Casteljau at 1/2. Multiply both child nets by 2^degree.
    l,r=[],[]
    while v:
        l.append(v[0]<<(len(v)-1))
        r.append(v[-1]<<(len(v)-1))
        v=[x+y for x,y in zip(v,v[1:])]
    return l,r[::-1]

def pos(v,depth=0):
    if min(v)>=0:
        assert max(v)>0
        return 1
    assert depth<40 and min(v[0],v[-1])>=0
    left,right=halve(v)
    assert left[-1]>0
    return pos(left,depth+1)+pos(right,depth+1)

def patch(T,depth=0):
    if all(min(row)>=0 for row in T):
        assert min(T[0][-1],T[-1][0],T[-1][-1])>0
        return 1
    assert depth<52 and min(T[i][j] for i in (0,-1) for j in (0,-1))>=0
    return sum(patch(list(zip(*child)),depth+1) for child in zip(*map(halve,T)))

def cost(c,channel,j):
    return int(c=='all' or (channel=='B' and (c=='B' or j==4)))

def dual(n,channel,J,coeff,c='all'):
    P=build(n,channel,coeff)
    b=P[0][0]
    leaves=0
    for j in (range(0,J,2) if channel=='A' else range(4,J)):
        L=j*(j+1)
        P[0][0]=b*cost(c,channel,j)
        v=[sum(t*L**k for k,t in enumerate(row)) for row in P]
        if channel=='A' and j==0 and c!='all':
            assert not any(v)
        else:leaves+=pos(control(v))
    P[0][0]=b*cost(c,channel,J)
    # Y=x(L-T), r=Y/(128+Y). Compactify the entire rectangular tail.
    T=J*(J+1)
    assert P[n][n]==0
    H=[[0]*(n+1) for _ in range(n)]
    for d,row in enumerate(P):
        for i,z in enumerate(row):
            if z:
                for k in range(i+1):
                    H[k][d-k]+=comb(i,k)*T**(i-k)*z
    tab=[]
    for k,row in enumerate(H):
        scale=128**k*factorial(k)*factorial(n-1-k)
        tab.append([t*scale for t in control(row)])
    return leaves+patch(tab)

def fixed_mass():
    # Independently bracket log 2 and the P1 Jacobi ratio.
    m=95
    lo=2*sum(Q(1,(2*k+1)*3**(2*k+1)) for k in range(m))
    hi=lo+Q(9,4*(2*m+1)*3**(2*m+1))
    def ratio_terms(x):
        h=g=x
        for i in range(1,10):
            old_h,old_g=h,g
            h,g=2*h-Q(1,i),Q(1,i)-g
        return 10*h-9*old_h,10*g-9*old_g
    h,g=map(sorted,zip(ratio_terms(lo),ratio_terms(hi)))
    assert h[0]>0>g[1]
    def height(t,l):
        r=(1+g[t]/h[t])/3
        F0,F2=2*l/3,5*(26*l/3-6)
        assert 0<r<Q(1,3) and 1-F0-F2-r>0 and F2>0
        return 6*F2/(1-F0-F2-r)
    a,b=height(0,lo),height(1,hi)
    assert Q('0.7235598051851984238300800167054867')<a<b<Q('0.7235598051851984238300800167054868')
    return a,b


def face(n,c,J,vals):
    # Prove strict inequality except on a finite threshold contact set.
    import math
    waves=[]
    for channel in 'AB':
        P=build(n,channel,vals)
        b=P[0][0]
        for j in (range(0,J,2) if channel=='A' else range(4,J)):
            L=j*(j+1)
            P[0][0]=b*cost(c,channel,j)
            if channel=='A' and j==0 and c!='all':continue
            v=[sum(t*L**k for k,t in enumerate(row)) for row in P]
            if sum(v)==0:waves.append((channel,j))
    # Threshold columns without the exchange entry, with a formal direction E.
    def col(sec,jj):
        ell=4 if sec=='B' else 0
        d=[comb(jj-ell,k)*comb(jj+ell+k,k) for k in range(n+1)]
        def f(i,j):
            if sec=='B':return d[j]
            return sum(d[k]*(-1)**(i+j-k)*comb(i+j-k,i) for k in range(j+1))
        return [1]+[f(i,r-i)-f(r-i,i) for r in range(2,n+1) for i in range((r+1)//2)]
    def ex(sec,j):
        return (21 if sec=='B' else 0)-j*(j+1)
    D=[col(*w) for w in waves]
    unit=lambda N,j:[int(i==j) for i in range(N)]
    nr=len(D[0])
    D.append(unit(nr,nr-n//2))
    basis=[]
    def reduce(v):
        for p,row in basis:
            if v[p]:
                a,b=row[p],v[p]
                v=[a*x-b*y for x,y in zip(v,row)]
                g=math.gcd(*v)
                if g:v=[x//g for x in v]
        return v
    for i,cl in enumerate(D):
        row=reduce(cl+unit(len(D),i)+[0])
        p=next(k for k in range(nr) if row[k])
        basis.append((p,row))
    def solve(col):
        r=reduce(col+[0]*len(D)+[1])
        assert r[-1] and not any(r[:nr])
        return [Q(-v,r[-1]) for v in r[nr:-1]]
    # The complete vector polynomial for A(L) is in span D by n+1-point interpolation.
    for j in range(0,2*n+1,2):
        if ('A',j) not in waves:solve(col('A',j))
    w=solve(unit(nr,0))
    assert min(w)>0
    q=sum(ex(*a)*p for p,a in zip(w,waves))
    assert q==vals[0]*sum(cost(c,*a)*p for p,a in zip(w,waves))
    return len(w),w[-1],waves

lean=here.parent/'lean'
degrees=(8,10,22,28,32)
def load(n,m):
    """Read the exact height, common denominator, triangular rows and both arrays."""
    key=f'C{m}{n}'
    theorem=(lean/('I'+key+'.lean')).read_text()
    J,d,e,f,b,D=map(int,re.search(r'Evidence ((?:\d+ ){6})mult',theorem)[1].split())
    assert (d,e,f)==(n,int(m=='b'),int(m!='g'))
    price=Q(b,D*factorial(n)**2)
    assert f'({price}:ℝ)' in theorem
    a=(lean/('L'+key+'.lean')).read_text()
    rows=ast.literal_eval(a.split('def mult : M :=')[1].split('theorem')[0].strip())
    assert [len(r) for r in rows]==[(k+1)//2 for k in range(2,n+1)]
    assert a.count(f'([{D}]::mult)')==2
    z=[price,Q(1)]+[Q(t,D) for r in rows for t in r]
    assert D==lcm(*(y.denominator for y in z))
    assert rows[-1][0]==0 and rows[-1][1]!=0
    for ch in 'AB':
        a=(lean/(key+ch+'.lean')).read_text()
        P0=ast.literal_eval(a.split('def P0 : M :=')[1].split('def priced')[0].strip())
        P=build(n,ch,z)
        assert P[0][0]==b
        P[0][0]=0
        T=J*(J+1)
        # Compare actual x^a Y^k entries with coefficients after the shift L -> T+Y/x.
        assert len(P0)<=n+1 and all(len(r)<=n+1-i for i,r in enumerate(P0))
        for d,row in enumerate(P):
            for k in range(d+1):
                lhs=sum(v*comb(i,k)*T**(i-k) for i,v in enumerate(row) if i>=k)
                rhs=P0[d-k][k] if d-k<len(P0) and k<len(P0[d-k]) else 0
                assert lhs==rhs
    return J,z

def rounded(t,places=15):
    w=round(t*10**places)
    return f'{w//10**places}.{w%10**places:0{places}}'

def run():
    lo,hi=fixed_mass()
    for n in degrees:
        ref=None
        for m,c in zip('bsg',('all','B','B4')):
            J,z=load(n,m)
            counts=[dual(n,ch,J,z,c) for ch in 'AB']
            rank,escape,waves=face(n,c,J,z)
            assert escape>0
            if ref is None:ref=rank,escape,waves
            assert ref==(rank,escape,waves)
            print(n,m,J,rounded(z[0]),'leaves',*counts,'rank',rank,flush=True)
            if m=='b':
                assert z[0]>hi
                print('contacts',waves)
                if n==32:
                    assert rank==62 and counts==[208,390] and J==86
                    assert z[0]-lo<Q('1.147e-12')
                    for k,change in [(0,Q(-1,10**24)),(2,Q(-1,10**24)),(2,Q(1,10**24)),(-15,Q(-1,10**10))]:
                        changed=z[:];changed[k]+=change
                        try:
                            for ch in 'AB':dual(n,ch,J,changed)
                        except AssertionError: continue
                        raise ValueError('perturbation was accepted')
                    print('PASS four perturbed functionals rejected')
    print('PASS all prices, arrays, continuous tails, contacts, escape directions and one-mass bracket')

if __name__=='__main__':run()
