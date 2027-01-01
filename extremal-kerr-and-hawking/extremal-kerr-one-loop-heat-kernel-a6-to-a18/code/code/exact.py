"""Reconstruct local traces over Q, integrate over the exterior, then unblind."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from math import comb, factorial
from flint import fmpq_mat, fmpq, fmpz, ctx
import json, sys, hashlib
ctx.threads=1
root=Path("data")
archive=root/'archive'
out=Path('certificates')
fields=('scalar','weyl','photon')
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def times(s,a): return tuple(s*x for x in a)
def sub(a,b): return add(a,times(-1,b))
@cache
def J(p,l):
    # integral from zero to one of t^p/(1+t^2)^l, in the basis (1,pi)
    assert 0<=p<=2*l-2
    if p>=2: return sub(J(p-2,l-1),J(p-2,l))
    if p==1: return (1-Q(1,2**(l-1)))/(2*l-2),Q(0)
    if l==1: return Q(0),Q(1,4)
    return times(Q(1,2*l-2),add((Q(1,2**(l-1)),0),times(2*l-3,J(0,l-1))))
@cache
def moment(a,b):
    # integral of Sigma Re(z^-a zbar^-b) dr dx, z=r-i*x
    w=a+b
    v=(Q(0),Q(0))
    for k in range(0,w+1,2):
        c=(-1)**(k//2)*sum((-1)**j*comb(b,j)*comb(a,k-j) for j in range(max(k-a,0),min(b,k)+1))
        v=add(v,times(c,sub(J(k,w-1),J(k+w-4,w-1))))
    return times(Q(2,w-4),v)
def basis(n):
    return [(w-j,j) for w in range(2*n+2,4*n-1) for j in range(w//2+1)]
def samples(host):
    data=[]
    for part in range(2):
        lines=(root/'samples'/f'{host}.{part}.txt').read_text().splitlines()
        assert len(lines)==112
        for line in lines:
            r,y,*t=line.split()
            assert len(t)==30
            data.append((int(r),int(y),[list(map(Q,t[i:i+10])) for i in [0,10,20]]))
    assert len({(r,y) for r,y,_ in data})==224
    return data
def solve(n,rows):
    # Multiply the linear system by 2 Sigma^(4n-2) row by row to clear coordinate denominators.
    B=basis(n)
    m=len(B)
    A=[]; Y=[]
    for r,y,t in rows:
        L=4*n-2
        u,v=r+y,r-y
        U=[u**j for j in range(L+1)];V=[v**j for j in range(L+1)]
        A.append([U[L-a]*V[L-b]+V[L-a]*U[L-b] for a,b in B])
        Y.append([fmpq(str(2*(u*v)**L*s[n])) for s in t])
    A0=fmpq_mat(A[:m]); Y0=fmpq_mat(Y[:m])
    C=A0.solve(Y0,algorithm='fflu')
    assert fmpq_mat(A)*C==fmpq_mat(Y)
    terms=[]; traces=[(Q(0),Q(0)) for _ in range(3)]
    for i,(a,b) in enumerate(B):
        c=[Q(str(C[i,k])) for k in range(3)]
        if any(c):
            z=moment(a,b)
            terms.append([a,b,*map(str,c),*map(str,z)])
            traces=[add(prev,times(val,z)) for prev,val in zip(traces,c)]
    print('n',n,'rank',m,'held out',len(rows)-m,'support',len(terms),'top weight',max(a+b for a,b,*_ in terms),flush=True)
    return terms,traces
def low(rows):
    # Evaluate boxes analytically as Laurent differentiations in u=r+y,v=r-y.
    # H Box = d_r D d_r - d_y Y d_y, H=u*v
    from collections import defaultdict
    def box(poly):
        R=defaultdict(Q)
        for (i,j),c in poly.items():
            # (D-Y)(d_uu+d_vv) + 2(D+Y)d_uv + (2r-2-2y)d_u + (2r-2+2y)d_v
            for du,dv,t in ((2,0,i*(i+1)),(0,2,j*(j+1)),(1,1,2*i*j),(1,0,-i),(0,1,-j)):
                P={(1,1):1,(1,0):-1,(0,1):-1}
                if du==dv: P={(2,0):Q(1,2),(0,2):Q(1,2),(1,0):-1,(0,1):-1,(0,0):2}
                if du+dv==1:P={(dv,du):2,(0,0):-2}
                for (p,q),h in P.items():R[i+du+1-p,j+dv+1-q]+=t*c*h
        return R
    def re(k):return {(k,0):Q(1,2),(0,k):Q(1,2)}
    polys=[re(6),re(9),box(re(6)),{(6,6):1},re(12),box(re(9)),box(box(re(6)))]
    for r,y,t in rows:
        x,z=Q(1,r+y),Q(1,r-y)
        p=[sum(c*x**a*z**b for (a,b),c in e.items() if c) for e in polys]
        for j,s in enumerate(t):
            assert s[:2]==[[1,4,4][j],0]
            assert s[2]==48*p[0]*[Q(1,180),Q(-11,180),Q(-7,360)][j]
            assert s[3]==([2,8,8][j]*p[1]/315 + [Q(3,70),Q(-38,105),Q(-2,21)][j]*p[2])
            assert s[4]==([8,132,-58][j]*p[3]/175+[4,16,16][j]*p[4]/105+
                [Q(2,1575),Q(-2,1575),Q(1,525)][j]*p[5]+[Q(2,525),Q(-29,1050),Q(-13,2100)][j]*p[6])
    assert [moment(*ab) for ab in [(6,6),(12,0),(9,0)]]==[(Q(5,48),0),(Q(1,720),0),(Q(-1,168),0)]
def residues(table):
    history={}
    for path in sorted(archive.glob('ext_*.json')):
        d=json.loads(path.read_text()); p=int(d.pop("P"))
        assert fmpz(p).is_prime()
        count=0
        for key,pair in d.items():
            n,k=map(int,key.split('_'))
            for v,h in zip(table[str(2*n)]['raw'][k],pair):
                z=Q(v)
                assert z.denominator%p and (z.numerator-z.denominator*int(h))%p==0
                count+=1
        assert count==6*(int(path.stem.split('_')[1])-2)
        history[path.name]=[p,count]
    assert len(history)==9
    return history
def run(host):
    rows=samples(host)
    low(rows)
    table={}
    for n in range(3,10):
        terms,raw=solve(n,rows)
        S,V,D=raw
        weights=[S,times(Q(-1,2),D),sub(V,times(2,S))]
        c={k:list(map(str,times(Q(-factorial(n-3),16),v))) for k,v in zip(fields,weights)}
        table[str(2*n)]={'rank':len(basis(n)),'held_out':len(rows)-len(basis(n)),
          'terms':terms,'raw':[list(map(str,v)) for v in raw],'coefficients':c}
    # First comparison with any of the upstream integrated values
    reference=json.loads((archive/'coef.json').read_text())
    primes=set()
    for k in fields:
        assert len(reference[k])==7
        for e,p,q,_ in reference[k]:
            assert table[str(2*e+4)]['coefficients'][k]==[p,q]
            for x in [p,q]:primes.update(int(a) for a,b in fmpz(Q(x).denominator).factor())
    assert max(primes)<=23
    raw=json.dumps(table,indent=2)+'\n'
    summary={'host':host,'points':len(rows),'density_checks_a0_to_a8':15*len(rows),
             'common_sha256':hashlib.sha256(raw.encode()).hexdigest(),
             'matched_rational_components':42,'denominator_primes':sorted(primes),
             'verified_residues':residues(table)}
    out.mkdir(exist_ok=True)
    (out/f'density-{host}.json').write_text(raw)
    (out/f'exact-{host}.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
if __name__=="__main__":run(sys.argv[1])
