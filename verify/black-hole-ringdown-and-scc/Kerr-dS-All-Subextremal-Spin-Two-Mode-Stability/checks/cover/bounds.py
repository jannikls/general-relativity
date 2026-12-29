"""Interval cross-check of the scaled current bounds on three dyadic charts."""
import sys, json, hashlib, base64, zlib
import flint
from flint import arb as R, ctx
ctx.prec=128
ctx.threads=1
zero, one=R(0),R(1)
eps=one/10000
def pos(x):
    assert x.is_finite()
    return x.lower() if x>0 else zero

# primed e,s,t, with one of them fixed at 1
def check(H,E,S,T):
    e,s,t=H*E,H*S,H*T
    x=1-e
    d=1+(1+x)*s
    n=d+1
    d1=d+s
    d0=d+x*s
    D=1-x*s
    j=d1*D
    O=s*E*n+d0*(1-s)*T
    b=1+x*s
    w0=d+(1+x+x*x)*s*s
    disc=w0*w0+4*x*d*s*s
    if not all(q>0 for q in (disc,w0,n*b,d1*(1+x),d0,d1,b,1+x)): return 'w'
    w=(w0+disc.sqrt())/2
    a=x*d/w
    al=a*s*s/w
    X=1+al
    l=d+(2*a-x)*s*s
    k=(1-t)*(E*(1-s)+2*(1+a)*S)/(1+x)+T*l/b
    if not (k>0 and k*k>0): return 'k'
    assert all(y>0 for y in (n,d0,d1,1+x,b,w))
    v=t*s/(n*b)+(1-t)/(d1*(1+x))
    u=T*D/b+(1-t)*E/(1+x)
    r=2*a*X*S/k*((1-t)/(1+x)+t*s/b)
    # upper envelope on a omega/m, an independent exact bound
    assert r.is_finite() and r.upper()>=0
    r=min(r.upper(),one/2)
    jg=a*(w*X)**2/(k*k)
    C=pos(S*n*jg*v*u)
    # endpoint tests for m=1, m=2. 1/m=0 follows analytically.
    gain=2*pos(d1)*C/(H*O).upper() if (H*O).upper()>0 else zero
    # Ratio u/O stays controlled even when E and T both approach zero.
    den1=((1+x)*s*n).upper()
    den2=(b*d0*(1-s)).upper()
    assert den1>0 and den2>0
    rat=min((pos(1-t)/den1).lower(),(pos(D)/den2).lower())
    gain=max(gain,pos(2*d1*S*n*jg*v*rat/H.upper()))
    gainZ=4*C/D.upper() if D.upper()>0 else zero
    for i, L in enumerate((5-21*al/10-10*r/3,
                           5*one/4+3*al/20-10*r/3+10*r*r/63)):
        if not L.is_finite(): return 'nonfinite'
        f=w*L+gain-(d0*(1-s)+3*H*O)/(1 if not i else 4)
        if not f>eps: return 'event'+str(i)
        G=w*L+gainZ-(2*j-s*e*n)/(1 if not i else 4)
        assert G.is_finite()
        if G>eps: continue
        if not i: return 'unbent1'
        if not (t<one/2 and s<1 and S>0 and jg>0 and D>0): return 'bend-domain'
        if not (jg*S*S*(1-t)>0 and d0*(1-s)>0): return 'bend-divisor'
        B=21*max(zero,(-G).upper())*j/(160*jg*S*S*(1-t))
        # Need upper bound on -G, using exact dyadic lower endpoint.
        assert B.is_finite() and B.upper()>=0
        B=B.upper()
        inv=s*e*n/(d0*(1-s))
        if not (B<1-eps and B*(1+3*t+2*inv)<3*(1-t)-eps): return 'slope'
        a0=4*B+2*B*B
        if not d1*n*v*u > S*a0*(t+inv):
            if not (d1*n*v*D/b>S*a0*H+eps and
                    d1*n*v*(1-t)/(1+x)>S*a0*s*H*n/(d0*(1-s))+eps):
                return 'beta'
        return 'bent'
    return 'plain'

def region(piece):
    chart=piece//8
    root=tuple((piece>>k)&1 for k in range(3))
    stack=[(1,root)]
    stats={'plain':0,'bent':0,'max_depth':0}
    tree=bytearray()
    while stack:
        dep,idx=stack.pop()
        box=[R(2*i+1,1)/2**(dep+1) for i in idx]
        assert all(q.lower()<=R(i)/2**dep and q.upper()>=R(i+1)/2**dep for q,i in zip(box,idx))
        box.insert(1+chart,one)
        outcome=check(*box)
        if outcome in ('plain','bent'):
            stats[outcome]+=1
            stats['max_depth']=max(stats['max_depth'],dep)
            tree.extend(bytes([1+(outcome=='bent')]))
        else:
            if dep>=26:
                raise AssertionError((piece,dep,idx,outcome,str(box),stats))
            tree.extend(b'\0')
            for k in range(7,-1,-1):
                stack.append((dep+1,tuple(2*i+((k>>l)&1) for l,i in enumerate(idx))))
    stats.update(digest=hashlib.sha256(tree).hexdigest(),flint=flint.__version__,bits=ctx.prec,
                 tree=base64.b64encode(zlib.compress(tree,9)).decode())
    return stats

if __name__=='__main__':
    piece=int(sys.argv[1])
    assert 0<=piece<24 and __debug__
    runs=[]
    for ctx.prec in (128,192):
        runs.append(region(piece))
    print(json.dumps(runs,sort_keys=True))
