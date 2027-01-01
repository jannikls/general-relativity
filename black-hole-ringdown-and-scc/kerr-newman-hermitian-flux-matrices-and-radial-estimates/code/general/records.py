"""Independent audit of regenerated exports using the earlier KKM scalar polynomial."""
from flint import ctx,arb
from pathlib import Path
from itertools import product
ctx.threads=1
ctx.prec=620
def ensure(ok):
    if not ok: raise ArithmeticError(row)
def rows(path):
    with open(path) as src:
        head=next(src).split()
        for line in src:
            f=line.split()
            if len(f)!=len(head): raise ValueError(f)
            yield tuple(f[:5]),list(map(arb,f[5:]))
def setup(key):
    ap,qp,m,f,slot=key
    a,Q=arb(ap)/100,arb(qp)/100
    D=1-Q*Q
    rh=1+(D-a*a).sqrt()
    w=a*int(m)*int(f)/(100*(rh*rh+a*a))
    return a,Q,rh,w,int(m),int(f)
for h,bits in product(('linuxA','linuxB','arm'),(256,512)):
    base=Path('results')/h
    tables={}
    for prefix in ('evidence/spectrum','roots','validated/flux','validated/interval'):
        data=list(rows(base/(prefix+str(bits)+'.dat')))
        tables[prefix]=dict(data)
        ensure(len(tables[prefix])==len(data))
    spec=tables['evidence/spectrum']
    brackets=tables['roots']
    ensure((len(spec),len(brackets))==(5040,2352))
    cnt=[0,0,0]; maxrad=arb(0)
    for row,(L,K,N,c,depth) in spec.items():
        a,Q,r,w,m,f=setup(row)
        q=Q*Q
        D=1-q
        j=a*w/D
        x=j*(j-m)
        mu=L*L-9/(4*q)
        l=3*(L-3/(2*Q))/Q
        # Eq. (4) without 144 omega^2 in signed coordinates.
        p=l*l*(mu+2)**2-4*l*(36+30*l+12*q*l*(1+l)+q*q*l**3)*x/3
        p+=16*l*D*(6+q*l)*j*j+48*(3+6*q*l+q*q*l*l)*x*x
        p-=576*q*x*(D*j*j+q*x*x)
        ensure(N>0 and c>0 and N.overlaps(q*p/9) and c.overlaps(q*(p+144*w*w)/72))
        ensure(K.overlaps(L*L-4*q*x) and (K>0 or K<0))
        maxrad=max(maxrad,L.rad())
        cnt[2]+=int(K<0)
        if 0<f<=100:
            ensure(K>L*L)
            if f==100:
                ensure((w*(r*r+a*a)-a*m).contains(0) and 2*(1-r)*K<0)
                cnt[1]+=1
            else:
                e=(a*m/w-a*a).sqrt()
                def P(t): return (w*(t*t+a*a)-a*m)**2-K*((t-1)**2+a*a-D)
                i,j0,k,n=brackets[row]
                ensure(r<i and i<j0 and j0<e and e<k and k<n)
                ensure((j0-i)*10**8<j0 and (n-k)*10**8<n)
                ensure(P(i)>0 and P(j0)<0 and P(k)<0 and P(n)>0 and (-P(e)).overlaps(depth))
                cnt[0]+=1
    ensure(cnt==[2352,336,20])
    for key in {row[:4] for row in spec}:
        vals=[spec[key+(str(s),)][0] for s in range(6)]
        ensure(all(not a.overlaps(b) for j,a in enumerate(vals) for b in vals[:j]))
    print(h,bits,'spectra, roots, sync, negative K',len(spec),*cnt,"max exported angular radius",maxrad.str(10))
    for name in ('flux','interval'):
        positive=0
        data=tables['validated/'+name]
        top=arb(0)
        for row,(L,gain,*errors) in data.items():
            f=int(row[3])
            ensure(gain>0 if 0<f<100 else gain<0)
            positive+=int(gain>0)
            ensure(gain.rad()<arb('2.65e-52')*abs(gain))
            ensure(all(u>0 for u in errors) and errors[4]<arb('1e-90') and errors[5]<150)
            top=max(top,*(e.upper() for e in errors[:4]))
            if name=='interval':
                pair=row[:2]+(str(-int(row[2])),)+row[3:]
                ensure(data[pair][1].overlaps(gain) and data[pair][0].overlaps(L))
        lim='1.236e-49' if bits==256 else ('1.354e-119' if name=='flux' else '2.452e-70')
        ensure(top<arb(lim))
        ensure((len(data),positive)==((24,16) if name=='flux' else (48,32)))
        print(name,len(data),positive,'max relative residual',top.str(14))
print('PASS independent all-export checks')
