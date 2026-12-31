if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Reconstruct partitions with rational interval stacks and an independent
legacy strip sweep. All accepted triangle centers tested from the original ODE."""
from independent import Series,arb,centre,pencil,rawF,require
from fractions import Fraction as R
from pathlib import Path
from math import prod
from collections import Counter
import subprocess,itertools,hashlib
def unpack(seed,word,alphabet):
    todo=[seed]
    for ch in word:
        box=todo.pop()
        if ch in alphabet:
            j=alphabet.index(ch)
            a,b=box[j]
            m=(a+b)/2
            for half in ((m,b),(a,m)):
                todo.append(box[:j]+(half,)+box[j+1:])
        else:
            yield ch,box
    require(not todo,'short word')
def units(r):
    return [(R(8),R(1),R(1)),(R(1,8),R(8),R(1)),(R(1,8),R(1),R(4)),(R(1,4),R(1),R(1))][r]
def full():
    counts=Counter()
    for r in range(4):
        vol=R(0)
        for n,i in enumerate(itertools.product(range(16),repeat=3)):
            region,idx,word=next(lines).split()
            require((int(region),int(idx))==(r,n),'seed')
            seed=tuple((a*b/16,(a+1)*b/16) for a,b in zip(i,units(r)))
            for ch,box in unpack(seed,word,'012'):
                vol+=prod(b-a for a,b in box)
                low,mid=zip(*((a,(a+b)/2) for a,b in box))
                if ch=='O':
                    require(r==3 and low[0]*low[2]>R(1,8),'excluded inside')
                    counts[r,'out']+=1
                else:
                    require(ch=='A','status')
                    counts[r,'in']+=1
                    if not low[1] or (r==1 and not low[0]): counts[r,'face']+=1
                    yield r,mid
        require(vol==prod(units(r)),'volume')
        print('full',r,'rectangular volume',vol,'in/out/face',*[counts[r,t] for t in ['in','out','face']])
    require(next(lines,None)==None and sum(counts[i,'face'] for i in range(4))==1932,'face/end')
def legacy():
    boxes=[tuple(map(R,s.split())) for s in Path('strip/legacy.txt').read_text().splitlines()]
    require(len(boxes)==len(set(boxes))==5222,'legacy')
    edges=sorted({R(1),R(2)}|{p for b in boxes for p in b[:2]})
    for a,b in zip(edges,edges[1:]):
        # On this entire strip physical kappa must lie in [l,h].
        l=max(R(0),(4/b**2-2)/(b+1))
        h=min(R(1),(4/a**2-2+R(17,20))/(a+1),(2-a)/a**2)
        seen=R(0)
        for s,t in sorted((s,t) for x,y,s,t in boxes if x<=a and b<=y):
            require(seen<=s<t<=1,'overlap')
            if s<=l:l=max(l,t)
            seen=t
        require(l>=h,'missing legacy interval')
    print('legacy',len(edges)-1,'exact vertical strips, covered')
def companion():
    for kind,l,h,roots,expected in [('base',R(15,100),1,680,766),('high',R(1,100),R(15,100),112,1232),('frontier',R(8219448,10**8),R(15,100),56,287)]:
        rows=Path('receipts/arm-256-'+kind+'.log').read_text().splitlines()[1:-1]
        require(len(rows)==roots,'seed count')
        area=R(0)
        count=0
        for n,s in enumerate(rows):
            j,t=s.split()
            i,k=divmod(n,8)
            a=R((l*100)//1+i,100)
            seed=((max(a,l),a+R(1,100)),(R(k,8),R(k+1,8)))
            require(int(j)==n,'seed index')
            for ch,((x,y),(u,v)) in unpack(seed,t,'XY'):
                require(ch=='+' and l<=x<y<=h and 0<=u<v<=1,'gap box')
                count+=1
                area+=(y-x)*(v-u)
        require(area==h-l and count==expected,'area')
        print(kind,count,'exact area',area)
def direct(r,mid):
    i,j,k=(arb(m.numerator)/m.denominator for m in mid)
    if r==0: x0,D=i,j
    if r==1: x0,D=1/i,i*j
    if r==2: x0,D,k=1/(i*j),j,i*k
    if r==3: x0,D=1/(i*j*k),j
    q=1-D
    Q=q.sqrt()
    aa=D*(1-k)
    c=centre(D,k*D)
    x=Series([x0,1])
    C=3/(2*Q)
    d=(C**2+4).sqrt()-C
    b=2*Q/D
    F=rawF(x,Q,aa)-aa*b*b
    Z=(x-c)/(x+c)
    B=q*aa/D
    G=B/(2+D*(x-c)**2/(x+c))
    f=(Z+2*Z**2/5)*(1+B/2-G)
    ds,shift=pencil(x,Q,aa,1,F)
    _,neg=pencil(x,Q,aa,-1,F)
    t=x+2/D
    V=shift+(2-b*(d/2-C)/t)/F
    residual=V-neg-(2-b*(d/2+C)/t)/F
    require(all(residual[z].contains(0) for z in [0,1]),'spin')
    h=f*ds(G)
    require((2*ds(f)+h)[0]>0,'kinetic')
    def pot(v):return (h*v-f*ds(v))[0]
    scale=x0 if not r else 1
    R0=F[0]*x0/(2+x0)
    factor=R0.sqrt()**3/scale
    base=factor*(pot(V)-ds(ds(ds(f)+h))[0]/2)
    linear=factor*pot((d-b/t)/(Q*F))
    alpha=factor*pot(1/F)
    gamma=-factor*h[0]/(aa*b*b)
    if r>1:gamma*=2*(1+D)*x0/R0
    rat=[D,D*x0,1,1][r]
    z=Z[0]
    n=Q*(C+d/2)
    require(alpha>0 and gamma>0,'channels')
    # Minimize w.r.t. |Q nu| in each channel, including a possible
    # interior minimizer. This is diagnostic only at box centers.
    for mu in [alpha,gamma]:
        y=abs(linear)*q/(2*mu)
        u=(y+n+abs(y-n))/2
        require(base+mu*(u*u-n*n)/q-abs(linear)*u>arb('0.0000027'),'bulk')
    return [base,linear/(z*rat),rat,alpha/z**2,gamma/(z*rat)**2,n,q,z]
if __name__=='__main__':
    legacy()
    companion()
    lines=iter(Path('receipts/arm.256.tree').read_text().splitlines())
    points=list(full())
    require(len(points)==27128,'seeds')
    payload=''.join(str(r)+' '+ ' '.join('%d %d'%(m.numerator,m.denominator) for m in t)+'\n' for r,t in points)
    cmp=subprocess.run(['./probe','512','1','3'],input=payload,text=True,capture_output=True,check=True)
    records=cmp.stdout.splitlines()[1:]
    require(len(records)==len(points),'point count')
    high=0
    for (r,mid),row in zip(points,records):
        ref=direct(r,mid)
        vals=[arb(v) for v in row.rstrip('|').split('|')]
        require(len(vals)==8,'fields')
        for idx,(v,u) in enumerate(zip(vals,ref)):
            diff=abs(v-u)/(1+abs(u))
            require(diff<arb('1e-30') and v.overlaps(u),(r,mid,idx,v,u))
            high=max(high,float(diff.upper()))
    print('all centers',len(points),'eight overlapping Arb fields each, max scaled interval discrepancy',high)
