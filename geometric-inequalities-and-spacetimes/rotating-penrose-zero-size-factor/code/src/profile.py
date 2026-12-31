"""Directed Arb tests. All integers on disk are in units of 10^-9."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
from flint import arb as A, fmpq as Q, ctx
import flint, socket, time, sys
from pathlib import Path
from bisect import bisect_left
ctx.threads=1
U=10**9
def scalar(i): return A(Q(i,U))
def read(name):
    txt=TABLES[name] if 'TABLES' in globals() else Path('weights/'+name+'.txt').read_text()
    head,x,p=[list(map(int,l.split())) for l in txt.strip().splitlines()]
    J,c,h,n=head
    assert len(x)==n+1 and len(p)==n and p[0]==x[0]==0 and x[n]==30*U
    assert all(a<b for a,b in zip(x,x[1:])) and min(p)>=0 and min(h,c,J)>0
    return scalar(J),scalar(c),scalar(h),x,list(map(scalar,p))
def check(name):
    J,c,h0,x,p=read(name)
    X=list(map(scalar,x))
    h=[None]*len(p)
    for i in reversed(range(1,len(p))):
        h[i]=h0
        assert p[i]**2 < 16*h0**2+2*h0/J**2
        h0+=p[i]*A(Q(x[i+1],x[i])).log()
    # tails beyond 30 are discarded in the lower bound. p=2h there.
    root=A(2).sqrt()
    sets=[(J,c)]
    if name=='timed':
        vals=[6332,6314,6293,6270,6246,6220,6193,6163,6116,6068]
        assert Q(sum(vals),100000)==Q(62215,100000)>c
        sets=[(J*A(Q(i,10)).root(3)**2,A(Q(v,10000))) for i,v in enumerate(vals,1)]
    if name=='new':
        sets=[(A(0),c)]
        # sqrt(1-2 z) >= 1 - 1.07 z for 0 <= z <= .47/4
        assert max(p)<A(Q(47,100)) and Q(107,100)**2*Q(47,400)<Q(14,100)
        loss=Q(107,100)*root*sum((X[i+1]-X[i])*q*q.sqrt() for i,q in enumerate(p))
        s=(3*c/2+2*h0).sqrt()
        print('s',s,'loss',loss,'integrated loss',4*loss*s/7)
        assert s>Q(13857,10000) and loss<Q(30716,100000)
        assert s>loss/4 and 4*loss*s/7<Q(245,1000)
    rows=[]
    for j,d in sets:
        K=[A(0)]
        for i in range(1,len(p)):
            z=p[i]-2*j**2*p[i]**2/(1+8*j**2*h[i])
            assert z>=0
            K.append(root*z.sqrt())
        rows.append((K,(3*d/2+2*h0).sqrt()))
    # Primitive at F with x cut off at F. No comparison of overlapping balls.
    pi4=A.pi()/4
    def primitive(F,k):
        f=scalar(F)
        res=[A(0)]
        for i in range(1,k+1):
            if x[i]>=F:
                res.append(f*pi4)
            else:
                u=X[i]/f
                res.append(f*(u*(1-u*u).sqrt()+u.asin())/2)
        return res
    def residual(F,cut,tail=False):
        k=bisect_left(x,cut)
        P=primitive(F,k)
        f=scalar(F)
        if cut<x[k]:
            if cut==F: P[-1]=f*pi4
            else:
                u=A(Q(cut,F))
                P[-1]=f*(u*(1-u*u).sqrt()+u.asin())/2
        delta=[b-a for a,b in zip(P[1:],P[2:])]
        base=A(0) if tail else 1/f
        return [base+sum(K[i]*dx for i,dx in enumerate(delta,1))-s for K,s in rows]
    lo=700000000
    assert all(1/scalar(lo)>s for K,s in rows)
    tail=residual(x[-1],x[-1],True)
    assert all(t>0 for t in tail),(name,'tail',tail)
    stack=[(lo,x[-1])]
    count=0
    least=[1.0]*len(rows)
    while stack:
        a,b=stack.pop()
        v=residual(a,a)+residual(b,a)
        if all(t>0 for t in v):
            count+=1
            for i,t in enumerate(v): least[i%len(rows)]=min(least[i%len(rows)],float(t.lower()))
        else:
            assert b-a>=2,(name,a,b,v)
            m=(a+b)//2
            stack.extend([(a,m),(m,b)])
    print(name,'cells',count,'h0',h0.str(16),'PSD/POS/left PASS')
    for (j,d),t,L in zip(sets,tail,least):
        print('  kernel j',j.str(10),'target',d.str(9),'right',t.str(9),'mesh lower (display) %.6g'%L)
print('Host',socket.gethostname(),'flint',flint.__FLINT_VERSION__,'python-flint',flint.__version__,flush=True)
for bits in [256,512]:
    ctx.prec=bits
    t=time.monotonic()
    for name in ['legacy'+str(k) for k in range(6)]+['full','new','timed']:
        check(name)
        sys.stdout.flush()
    print('PROFILE PASS',bits,'seconds %.3f'%(time.monotonic()-t),flush=True)
