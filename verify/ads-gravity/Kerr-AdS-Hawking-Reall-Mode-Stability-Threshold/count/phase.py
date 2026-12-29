"""Finite-frequency index by the two phase levels. Read outward printed balls."""
from flint import arb as A,acb as C,ctx
import sys
from pathlib import Path
from fractions import Fraction
ctx.prec=256
q=A(9)/25
R=A(3)/5
pi=A.pi()
base=Path(__file__).resolve().parents[1]
def need(t,*reason):
    if not t: raise ValueError(*reason)
def check(m,j,sign,b):
    a,l,phi,re,im=(b[k] for k in ('a','lambda','arg_v','Re_vz_over_v','Im_vz_over_v'))
    L=l+1+a*a
    M=(q+a*a)*(1+q)/(2*R)
    t=m*a*(1-a*a)/(q+a*a)
    D=C(L*L-(1+a*a)**2-12*a*a-12*q*t*t,2*R*t*(1+a*a-3*q-3*a*a/q-4*L))
    eta=12*M*t
    ca=abs(D)**2-eta**2
    Z=4*t*(2*(q+a*a)+2+l-2*t*t)
    N=2*a*a*(l-6)-8*(l+1)*t*t+8*t**4+l*(l+2)-4*t*t*(5*q+2*a*a)
    E=C(N-Z*im,eta+Z*re)
    err=E-D*C(0,-2*phi).exp()
    need(err.contains(0) and abs(err)<A('1e-20'),'jet mismatch',err)
    need(Z<0 and ca>0 and im<0,'chart',Z,ca,im)
    arg=(-D).arg()-pi
    X=[(arg-2*phi-C(e*ca.sqrt(),eta).arg())/(2*pi) for e in (1,-1)]
    fmt=lambda x:x.str(13)
    if sign==0:
        n=[int(x.floor().unique_fmpz()) for x in X]
        need(all(p<x and x<p+1 for p,x in zip(n,X)),'endpoint')
        out=-sum(n)
    else:
        n=[x.unique_fmpz() for x in X]
        need(sum(i is not None for i in n)==1,'root level')
        out=None
    print(m,j,sign,fmt(a),*map(fmt,X),'levels' if sign else 'index',n if sign else out)
    return out
path=Path(sys.argv[1]) if len(sys.argv)>1 else base/'interval/release.log'
expected=(base/'interval/roots.txt').read_text().splitlines()+(base/'interval/endpoints.txt').read_text().splitlines()
blocks=path.read_text().split('input ')
need(len(expected)==45 and not blocks[0] and [b.splitlines()[0] for b in blocks[1:]]==expected,'record inventory')
rows={}
for block in blocks[1:]:
    head,*tail=block.strip().splitlines()
    m,j,sgn,a,l=head.split()
    m,j,sgn=map(int,(m,j,sgn))
    if m not in (8,10,12,16) or A(a)>A(91)/100:continue
    b={s.split(' ',1)[0]:A(s.split(' ',1)[1]) for s in tail if s.split(' ')[0] in ('a','lambda','arg_v','Re_vz_over_v','Im_vz_over_v')}
    need('PASS' in tail,'status')
    val=check(m,j,sgn,b)
    rows.setdefault((m,j),[]).append((Fraction(a),sgn,val))
need(set(rows)=={(8,0),(10,0),(12,0),(12,1),(16,0),(16,1)},'branch inventory')
for key,t in sorted(rows.items()):
    t.sort()
    n=t[0][2]
    need(n==3 and t[0][0]==Fraction(9,25),'start')
    delta=0
    for a,s,k in t:
        if s:delta+=s
        else:need(k-n==delta,'unaccounted net crossings',key,a,k-n,delta)
    print('PASS',key,'signed total',delta)
# Once excluded by the lower test a branch contributes its last signed change.
ends={(12,1):76,(16,1):82}
targets={8:([36,90],[0,1]),10:([36,50,69,90],[0,1,2,1]),
         12:([36,50,65,90],[0,1,2,1]),16:([36,45,50,55,65,76,85,90],[0,1,2,3,4,3,2,1])}
for m,(grid,want) in targets.items():
    totals=[0]*len(grid)
    roots=[]
    for key,t in rows.items():
        if key[0]!=m:continue
        terminal=ends.get(key,90)
        nodes={a:k for a,s,k in t if not s}
        need(set(nodes)=={Fraction(min(b,terminal),100) for b in grid},key,'grid')
        need(len(nodes)==sum(s==0 for a,s,k in t),key,'duplicate endpoint')
        roots.extend((a,s) for a,s,k in t if s)
        for i,b in enumerate(grid):
            totals[i]+=nodes[Fraction(min(b,terminal),100)]-3
    need(totals==want,m,totals)
    need(len(roots)==len(grid)-1,'root count',m)
    for i,(l,r) in enumerate(zip(grid,grid[1:])):
        need([s for a,s in roots if l<100*a<r]==[totals[i+1]-totals[i]],'interval signs',m,l,r)
    print('PASS m',m,'spins/100',*grid,'growing counts',*totals)
