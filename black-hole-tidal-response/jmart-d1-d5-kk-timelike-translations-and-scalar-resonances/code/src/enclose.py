"""A posteriori finite-section zero certificate. No assertion on tails of
the infinite continued fraction or angular operator. See the accompanying paper."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from modes import C,R,ctx,coeffs,jobs
import json,sys
def box(v,r): return v+C(R(0,r),R(0,r))
def bd(v): return abs(v).upper()
def finite(z,L,m,l,n,size,r):
    # Return enclosures on a complex bidisc. a,b,d,f,g are balls throughout.
    a,b,d,f,g,w=coeffs(box(z,r),box(L,r),m,'sol')
    t=C(0)
    err=R(0)
    for k in range(n,0,-1):
        alpha=(k+1)*(k+1+a)
        beta=f+k*(b-2*k)
        gamma=g+(k-1)*(k-1+d)
        den=beta+alpha*t
        loss=bd(alpha)*err
        gap=den.abs_lower()-loss
        assert gap>0,(l,m,k,gap)
        base=-gamma/den
        # exact Mobius variation in a disk. Include every rounding error.
        err=(base.rad()+bd(base)*loss/gap).upper()
        t=base.mid()
    rad=f+(1+a)*box(t,err)
    # symmetric Legendre matrix, eliminate all rows except the selected l
    w2=w*w
    lo=abs(m)
    e=[(R((j+1)**2-m*m)/((2*j+1)*(2*j+3))).sqrt() for j in range(lo,lo+size)]
    order=[j for j in reversed(range(size)) if j!=l-lo]+[l-lo]
    H={}
    def write(i,j,a):
        H[i,j]=H[j,i]=a
    for i in range(size):
        write(i,i,(i+lo)*(i+lo+1)-box(L,r)+4*w2*(e[i]**2+(e[i-1]**2 if i else 0)))
        if i+1<size: write(i,i+1,320*w2*e[i])
        if i+2<size: write(i,i+2,4*w2*e[i]*e[i+1])
    for step,k in enumerate(order[:-1]):
        p=H[k,k]
        assert p.abs_lower()>0
        near=[i for i in order[step+1:] if (i,k) in H]
        for s,i in enumerate(near):
            for j in near[s:]:
                write(i,j,H.get((i,j),C(0))-H[i,k]*H[k,j]/p)
    return rad,H[l-lo,l-lo]

def check(row):
    z,L=C(*row['z']),C(*row['L'])
    l,m=row['l'],row['m']
    # r<h_outer. h is the step used ONLY to bound the derivative at the centre.
    outer=R(2)**-38
    h=R(2)**-120
    r=R(2)**-128
    f=lambda x,y,rad=R(0): finite(x,y,m,l,9600,62,rad)
    B=max(map(bd,f(z,L,outer)))
    v=f(z,L)
    w=f(z+h,L)
    t=f(z,L+h)
    rem=B*h/(outer*(outer-h))
    a,c=[box((u-p)/h,rem) for u,p in zip(w,v)]
    b,d=[box((u-p)/h,rem) for u,p in zip(t,v)]
    det=(a*d-b*c).abs_lower()
    assert det>0
    inv=(max(bd(d)+bd(b),bd(c)+bd(a))/det).upper()
    residual=max(map(bd,v))
    step=inv*(residual+B*r*r/(outer*(outer-r)))
    # Bound analytic remainder on 2r and use Cauchy again in any direction.
    lip=inv*B*4*r/(outer*(outer-2*r))
    assert step<r and lip<1
    print(l,m,*[q.str(6) for q in (B,residual,det,inv,step/r,lip)],sep='\t',flush=True)

if __name__=='__main__':
    with open(sys.argv[1]) as inp:
        meta=json.loads(next(inp))
        assert meta['bits'] in (256,512) and meta['threads']==1
        ctx.prec=meta['bits']
        ctx.threads=1
        print(meta,flush=True)
        print('l m sup_F residual det_lower inv_bound step/r lip')
        rows=[json.loads(line) for line in inp]
        assert [(a['case'],a['l'],a['m']) for a in rows]==[x[:3] for x in jobs]
        for row in rows[:14]: check(row)
        print('PASS 14 finite systems')
