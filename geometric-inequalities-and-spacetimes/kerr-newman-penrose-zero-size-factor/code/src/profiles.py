"""Independent time-dependent certificate. Run from the package root on a worker."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
import flint,json,socket,time
from flint import arb as A, fmpq as Q,ctx
from bisect import bisect_left
from pathlib import Path
ctx.threads=1
def r(a,b=1):return A(Q(a,b))
def check():
    data=json.loads(Path('weights/full.json').read_text())
    x=data['x']
    assert all(type(i)==int for i in x) and x[0]==3000 and x[-1]==60000000
    assert all(i<j for i,j in zip(x,x[1:]))
    dx=[r(b,a).log() for a,b in zip(x,x[1:])]
    rows=[]
    U=r(104,1000)
    def height(p,t):
        out=[t]
        for y,z in zip(reversed(p),reversed(dx)):out.append(out[-1]+y*z)
        return out[::-1]
    assert len(data['rows'])==25
    for k,junk,unused,raw in data['rows']:
        assert len(raw)==len(dx) and all(type(a)==int and a>0 for a in raw)
        assert type(k)==type(junk)==int and k>=0 and junk>0
        S,s=r(k,1000),r(junk,10**6)
        P=[r(i,10**9) for i in raw]
        H=height(P,r(1,500000))
        C=[]
        for p,h in zip(P,H[1:]):
            rad=1-8*U*p/(1+8*U*h)
            assert rad>0
            c=((2*p/(1+rad.sqrt())-p)/U).max(2*p*p)*r(100001,100000)
            assert c>2*p*p and c*(1+8*U*h)>2*(p+U*c)**2
            C.append(c)
        D=height(C,A(0))
        assert 4*D[0]/3 < r(403,1000)
        rows.append((S,s,P,H,C,D))
        print('knot',k,'height',H[0].str(12),'correction', (4*D[0]/3).str(12))
    assert rows[0][0]==0 and rows[-1][0]>r(3399,1000)
    root2=A(2).sqrt()
    R=r(67,100)
    for raw,(a,l,p,h,c,d),(b,m,q,g,e,f) in zip(data['rows'],rows,rows[1:]):
        assert b>a and l>m
        rate=A(2) if raw[0]<1260 else r(5,4)  # integer shift in thousandths
        for i in range(len(h)):
            cost=rate*b*((h[i]-g[i])+U*(d[i]-f[i]).max(A(0))).max(A(0))/(b-a)
            slope=A(0)
            for k in (i-1,i):
                if 0<=k<len(p):slope=slope.max((p[k]+U*c[k]).max(q[k]+U*e[k]))
            assert 2*h[i].min(g[i])-cost>U*slope*slope,(i,a,b)
        L=l*(R+a).sqrt();M=m*(R+b).sqrt()
        # Test all lambda by balls, evaluating affine expressions in slope form.
        for i in range(16384):
            t=A(Q(2*i+1,32768),Q(1,32768))
            z=a+(b-a)*t
            s2=(L+(M-L)*t)**2/(R+z)
            base=2*(s2-2*(h[0]+(g[0]-h[0])*t))/3
            assert s2*(1+r(65,100)*z)<r(193,100) and (L+(M-L)*t)**2<2
            assert base*(1+r(505,1000)*z)>r(64015,100000),(a,i,base*(1+r(505,1000)*z))
    print('correction, time derivative, shear and interpolation PASS',len(rows)-1,flush=True)
    kernels=[[root2*v.sqrt() for v in row[2]] for row in rows]
    pi4=A.pi()/4
    def margins(F,t,tail=False):
        f=r(F,10**6)
        def prim(y):
            if y==F:return f*pi4
            z=r(y,F)
            return f*(z*(1-z*z).sqrt()+z.asin())/2
        knots=x[:bisect_left(x,t)]+[t]
        G=list(map(prim,knots))
        I=[v-u for u,v in zip(G,G[1:])]
        base=A(0) if tail else 1/f
        return [base+sum((u*v for u,v in zip(kernel,I)),A(0))-s*(1+S/(2*f*f)).sqrt()
                for kernel,(S,s,*_) in zip(kernels,rows)]
    end=x[-1]
    tail=margins(end,end,True)
    assert all(v>0 for v in tail)
    stack=[(550000,end)]
    count=0;least=[A(1)]*len(rows)
    while stack:
        a,b=stack.pop()
        left=margins(a,a);right=margins(b,a)
        if all(v>0 for v in left+right):
            count+=1
            least=[l.min(u).min(v) for l,u,v in zip(least,left,right)]
        else:
            assert b-a>=2,(a,b,left,right)
            m=(a+b)//2
            stack.extend([(a,m),(m,b)])
    for row,t,u in zip(rows,tail,least):
        print('shift',row[0].str(6),'mesh',u.str(10),'tail',t.str(10))
    print('common equator subdivision',count,'boxes',len(rows),'profiles')
print('Host',"worker",'FLINT',flint.__FLINT_VERSION__,'python-flint',flint.__version__,flush=True)
for bits in [256,512]:
    ctx.prec=bits
    t=time.monotonic()
    check()
    print('PROFILE PASS',bits,'seconds %.3f'%(time.monotonic()-t),flush=True)
