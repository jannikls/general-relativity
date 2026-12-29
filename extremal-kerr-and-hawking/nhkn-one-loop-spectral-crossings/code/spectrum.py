"""Ordered synchronous angular values at a specified angle. No exterior boundary conditions."""
import argparse
from fractions import Fraction
from flint import arb,ctx
from evaluate import value
__author__ = "Jannik Schilling"

class Ambiguity(Exception):
    pass

def operator(m,t,depth):
    levels=[(l,s) for l in range(m,m+depth+1) for s in (1,2) if l>=s]
    idx={key:i for i,key in enumerate(levels)}
    n=len(levels)-2
    X=[{} for _ in levels]
    Y=[{} for _ in levels]
    def add(mat,i,key,v):
        if key in idx:
            j=idx[key]
            mat[i][j]=v
            mat[j][i]=v
    for i,(l,s) in enumerate(levels):
        F=(arb((l+1)**2-m**2)/((2*l+1)*(2*l+3))).sqrt()/(l+1)
        add(X,i,(l,s),-arb(m*s)/(l*(l+1)))
        add(X,i,(l+1,s),F*arb((l+1)**2-s*s).sqrt())
        if s==1:
            add(Y,i,(l,2),m*arb((l-1)*(l+2)).sqrt()/(l*(l+1)))
            add(Y,i,(l+1,2),F*arb((l+2)*(l+3)).sqrt())
        else:
            add(Y,i,(l+1,1),-F*arb((l-1)*l).sqrt())
    b=2*m*((1-t)*(1-2*t)).sqrt()
    constant=m*m*t*(5*t-6)
    rows=[]
    for i,(l,s) in enumerate(levels[:n]):
        a={i:arb(2*l+1)**2/4+constant}
        def plus(j,v):
            if i<=j<n:a[j]=a.get(j,0)+v
        for j,y in Y[i].items():plus(j,b*y)
        for k,x in X[i].items():
            plus(k,m*(6*t-2 if s==1 else 2)*x)
            for j,y in X[k].items():plus(j,-(m*t)**2*x*y)
        if max(a)>i+4:raise ArithmeticError("band")
        rows.append([a.get(j,arb(0)) for j in range(i,i+5)])
    def inertia(e,penalty):
        A=[r.copy() for r in rows]
        ans=0
        for i in range(n-1,-1,-1):
            p=A[i][0]-e
            if i>=n-4:p-=penalty
            if not p.is_finite() or p.contains(0):raise Ambiguity()
            if p<0:ans+=1
            for j in range(max(0,i-4),i):
                f=A[j][i-j]/p
                for k in range(j,i):A[j][k-j]-=f*A[k][i-k]
        return ans
    W=2*m+(m*t)**2
    gap0=arb(2*(m+depth)+1)**2/4+constant-W
    def count(e):
        if not gap0>e:raise Ambiguity()
        lo=inertia(e,0)
        hi=inertia(e,W**2/(gap0-e))
        if lo!=hi:raise Ambiguity()
        return lo
    return count

def enclose(m,t,rank=0):
    if m<0 or rank<0:raise ValueError('negative label')
    if m==0:return arb(2*((rank+1)//2)+3)**2/4
    if t.is_zero():
        # RN multiplets ordered with multiplicity.
        l=max(m,2)
        r=max(m,1)+2
        for _ in range(rank):
            if l<=r:l+=1
            else:r+=1
        return arb(2*min(l,r)-1)**2/4
    # Min-max about the corresponding ordered eigenvalue of the free operator.
    level=m+(rank+(m==1))//2
    center=arb(2*level+1)**2/4+m*m*t*(5*t-6)
    W=2*m+(m*t)**2+1
    l,r=(center-W).lower(),(center+W).upper()
    depth=level-m+44
    count=operator(m,t,depth)
    while not r-l<arb('1e-93'):
        for numerator in (8,7,9,5,11):
            v=(l+(r-l)*numerator/16).mid()
            if not l<v<r:raise ArithmeticError("working precision")
            try:k=count(v)
            except Ambiguity:continue
            if k<=rank:l=v
            else:r=v
            break
        else:
            depth+=32
            if depth>level-m+300:raise ArithmeticError("unresolved angular tail or pivot")
            count=operator(m,t,depth)
    if not count(l)<=rank<count(r):raise ArithmeticError("isolation")
    return l.union(r)

def lowest(t):
    if t>=arb(1)/5 or (5*t).contains(1):
        if not t>arb(1)/5:raise ArithmeticError('input touches accumulation threshold')
        return None
    f=(1-t)*(1-5*t)
    b=(1-t*t).sqrt()-2*((1-t)*(1-2*t)).sqrt()
    best=arb(9)/4
    m=1
    while True:
        if m>=5 and 2*f*m+b>0 and f*m*m+b*m-24>best:return best
        if m<5 or not f*m*m+b*m-24>best:
            v=enclose(m,t)
            if v<best:best=v
            elif not best<v:best=best.union(v)
        m+=1

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fraction',type=Fraction,help='2 chi / pi')
    parser.add_argument('--m',type=int,help='absolute azimuth, omit to minimize over all m')
    parser.add_argument('--rank',type=int,default=0,help='ordered index from zero within this m')
    args=parser.parse_args()
    f=args.fraction
    if not 0<=f<=1:raise ValueError('angle domain')
    if args.m is None and args.rank:raise ValueError('rank requires m')
    if args.m is None and f>=Fraction(1,3):
        print('infimum D = -infinity')
        return
    ctx.prec=640+4*f.denominator.bit_length()
    a=(value(f)*arb.pi()/2).sin() if f!=1 else arb(1)
    t=a*a/(1+a*a)
    d=lowest(t) if args.m is None else enclose(args.m,t,args.rank)
    if d is None or not d.is_finite() or not d.rad()<arb('1e-88'):raise ArithmeticError('unresolved')
    re=arb(1)/2
    im=arb(0)
    if d>0:re+=d.sqrt()
    elif d<0:im=(-d).sqrt()
    else:
        err=arb(0,abs(d).upper().sqrt())
        re+=err
        im+=err
    for name,y in [('D',d),('effective mass squared',d-arb(1)/4),('Re Delta',re),('Im Delta',im)]:
        if not y.rad()<arb('1e-43'):raise ArithmeticError('indicial precision')
        print(name,y.str(46))

if __name__=='__main__':main()
