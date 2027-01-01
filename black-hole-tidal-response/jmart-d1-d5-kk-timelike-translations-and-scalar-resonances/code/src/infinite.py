"""Infinite minimal radial ratio with contractive disks, plus a bounded
angular Schur complement. All parameters use closed complex boxes.
See the accompanying paper for the two tail lemmas and the outgoing boundary argument."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from enclose import box,bd
from modes import C,R,I,ctx,coeffs,jobs
import json,sys

def start(a,b,d,f,g,w,n):
    # For all k>=n+1 set u=1/sqrt(k), u<=U. Centre r_k=1-s*u.
    A=(2+a).real
    T=(1+a).real
    assert a.imag==0 and A>0 and T>0
    s=(-4*I*w).sqrt()
    U=1/R(n+1).sqrt()
    c=s.real.lower()/2
    g2,g4=bd(d-2),bd(1-d+g)
    F=bd(b+A)
    AA=A+T*U**2
    GG=g2+g4*U**2
    eps=bd(s)*(R(1)/2+AA)+bd(f+T)*U
    D=s.real.lower()-c-F*U-eps*U**2-c*AA*U**2
    P=AA+GG+AA*GG*U**2
    mu=(2*D-P*U)/(1+D*U)**2
    err=bd(s)*F+(1+bd(s)*U)*eps+g4*U
    assert c>0 and D>0 and mu>0 and mu*U<1 and err*U<mu*c, (err*U,mu*c)
    # |1-su|^2 <= (1-3*c*u/2)^2 gives |t_k| <= 1-c*u/2.
    assert 3*c*U/2<1 and bd(s)**2*U<c
    t=1-s*U
    return t.mid(),(t.rad()+c*U).upper(),(mu,c,err*U/(mu*c))

def infinite(z,L,m,l,n,size,r):
    a,b,d,f,g,w=coeffs(box(z,r),box(L,r),m,'sol')
    t,err,stats=start(a,b,d,f,g,w,n)
    for k in range(n,0,-1):
        alpha=(k+1)*(k+1+a)
        beta=f+k*(b-2*k)
        gamma=g+(k-1)*(k-1+d)
        den=beta+alpha*t
        loss=bd(alpha)*err
        gap=den.abs_lower()-loss
        assert gap>0,(l,m,k,gap)
        base=-gamma/den
        err=(base.rad()+bd(base)*loss/gap).upper()
        t=base.mid()
    rad=f+(1+a)*box(t,err)
    # c is a norm-one multiplication operator. The omitted angular tail
    # only touches the last two rows. Enclose its entire Schur correction.
    w2=w*w
    lo=abs(m)
    perturb=324*bd(w2)
    gap=(2*l if l>lo else 2*(l+1))
    assert 2*perturb<gap and bd(box(L,r)-l*(l+1))<gap/2
    denom=(lo+size)*(lo+size+1)-bd(box(L,r))-perturb
    assert denom>0
    delta=perturb**2/denom
    e=[(R((j+1)**2-m*m)/((2*j+1)*(2*j+3))).sqrt() for j in range(lo,lo+size)]
    order=[j for j in reversed(range(size)) if j!=l-lo]+[l-lo]
    H={}
    def write(i,j,a):
        H[i,j]=H[j,i]=a
    for i in range(size):
        write(i,i,(i+lo)*(i+lo+1)-box(L,r)+4*w2*(e[i]**2+(e[i-1]**2 if i else 0)))
        if i+1<size: write(i,i+1,320*w2*e[i])
        if i+2<size: write(i,i+2,4*w2*e[i]*e[i+1])
    for i in (size-2,size-1):
        for j in range(i,size): write(i,j,box(H[i,j],delta))
    for step,k in enumerate(order[:-1]):
        p=H[k,k]
        assert p.abs_lower()>0
        near=[i for i in order[step+1:] if (i,k) in H]
        for s,i in enumerate(near):
            for j in near[s:]:
                write(i,j,H.get((i,j),C(0))-H[i,k]*H[k,j]/p)
    return (rad,H[l-lo,l-lo]),stats

def check(row,n,size):
    z,L=C(*row['z']),C(*row['L'])
    l,m=row['l'],row['m']
    assert z.real>abs(z.imag)+R('1e-10') and z.imag < -R('1e-10')
    outer=R(2)**-38
    h=R(2)**-66
    r=R(2)**-64
    F=lambda x,y,rad=R(0): infinite(x,y,m,l,n,size,rad)
    vals,(mu,c,margin)=F(z,L,outer)
    B=max(map(bd,vals))
    v=F(z,L)[0]
    w=F(z+h,L)[0]
    t=F(z,L+h)[0]
    rem=B*h/(outer*(outer-h))
    a,e=[box((u-p)/h,rem) for u,p in zip(w,v)]
    b,d=[box((u-p)/h,rem) for u,p in zip(t,v)]
    det=(a*d-b*e).abs_lower()
    assert det>0,(a,b,e,d)
    inv=(max(bd(d)+bd(b),bd(e)+bd(a))/det).upper()
    residual=max(map(bd,v))
    step=inv*(residual+B*r*r/(outer*(outer-r)))
    lip=inv*B*4*r/(outer*(outer-2*r))
    assert step<r and lip<1
    print(l,m,*[q.str(7) for q in (mu,c,margin,B,residual,det,inv,step/r,lip)],sep='\t',flush=True)

if __name__=='__main__':
    n=int(sys.argv[2]) if len(sys.argv)>2 else 100000
    with open(sys.argv[1]) as inp:
        meta=json.loads(next(inp))
        assert meta['bits'] in (256,512) and meta['threads']==1
        ctx.prec=meta['bits']
        ctx.threads=1
        print(meta,'n',n,'size',62,flush=True)
        print('l m mu c tail_ratio sup_F residual det_lower inv_bound step/r lip')
        rows=[json.loads(line) for line in inp]
        assert [(a['case'],a['l'],a['m']) for a in rows]==[x[:3] for x in jobs]
        for row in rows[:14]: check(row,n,62)
        print('PASS 14 infinite systems')
