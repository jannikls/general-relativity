"""Read the full-interval enclosure output. Arithmetic in Arb at each precision."""
from pathlib import Path
import re,sys
from flint import arb as B,ctx
if not __debug__: raise RuntimeError("Enable assertions")
def toks(s): return re.findall(r'\[[^\]]+\]|\S+',s)
def ceil(x):return int((x*10**6).upper().ceil().unique_fmpz())
def floor(x):return int((x*10**6).lower().floor().unique_fmpz())
def series(first,ratio):
    assert first>=0 and 0<ratio<1
    return first/(1-ratio)
def tails():
    pi=B.pi();z=B(26)/25;d=B(1)/25;J=(1+z*z)/(16*pi*pi);H=(z*z-1)/4
    assert (z*z-1)/(z*z+1)<d and 1/(4*H)>10
    # Finite complement, including the negative m's. Both half-lines.
    T=B(10)
    finite=4*J*181**2*8*(1+180+180+T)**2*T*(-2*pi*T).exp()/(2*pi-3/T)
    # Large degree with m<=l/3. Use a central window of radius l/4.
    l=B(180);w=B('0.18');beta=B('0.8')
    assert z/6+H/4<w and 1-2/l**2-2*w/l-8*w*w>beta**2
    assert beta*l>10
    rate=-pi/4-w*d+2*beta*((4*beta/(w*d)).log()-1)+B('0.1').log()/l-2*pi*(4*w+B(1)/4)
    assert rate>1
    core=series(4*(l+1)*J*8*(1+3*l)**2*l*(-rate*l).exp(),(1+1/l)**4*(-rate).exp())
    T=l/4
    outer=series(4*(l+1)*J*4*8*(1+2*l+T)**2*T*(-2*pi*T).exp()/(2*pi-3/T),
                 (1+1/l)**4*(-pi/2).exp())
    # m>=60 and l<3m, first term bounds either species.
    b=B(60);f=B('.12');T=f*b;C=z/2+H*f
    assert C<B('.53') and (9+3/b+C*C+2*C/b)/(1-1/b)<11
    r=B('.41')
    strip=series(J*(2*b)*(11*b)*(2*T)*(T+1/(2*pi))*((-r*b).exp()+(-5*b).exp())/(1-(-10*b).exp()),
                 (1+1/b)**4*(-r).exp())
    far=series(J*(2*b)*(11*b)*4*T*(-2*pi*T).exp()/(2*pi-3/T),
               (1+1/b)**3*(-2*pi*f).exp())
    parts=[finite,core,outer,strip,far]
    print('TAILS',*[p.str(13) for p in parts],'sum',sum(parts).str(14))
    return sum(parts)
def collect(s,bits):
    ctx.prec=bits
    rows=s.splitlines()
    assert rows[0].startswith(f'CAP {bits} FLINT ') and rows[-1]==f'END {bits}'
    assert len(rows)==155 and rows[1].startswith('STRIP 960 ') and B(rows[1][10:])>B('.41')
    fits={}
    for line in rows[2:34]:
        tag,M,n,k,R,Q,E,F=toks(line);M=int(M)
        assert tag=='FIT' and M not in fits and 1<=M<=32
        assert all(8<=int(x)<=160 and int(x)%2==0 for x in [n,k])
        assert B(R)<B('.5') and B(Q)<B('1e-5') and B(E)>=0 and B(F)>=0
        fits[M]=B(F)
    groups=[[B(0) for _ in range(3)] for i in range(2)]
    leaves=0
    for M,line in enumerate(rows[34:-1]):
        tag,m,l,n,u,a,h,r,f=toks(line)
        assert tag=='MODE' and M==int(m) and int(l)==max(M,2-M%2)
        assert int(n)==(4 if M<14 else 2) and int(u)>0
        leaves+=int(u)
        a,h,r,f=map(B,(a,h,r,f))
        assert minval([a,h,r,f])>=0 and f.overlaps(fits.get(M,B(0)))
        assert (r-a-h).lower()<=0 and (r-a).upper()>=0 and (r-h).upper()>=0
        g=groups[M%2];g[0]+=f;g[1 if M else 2]+=r
    print('PARTITION',bits,'M=0..119, 32 direct fits, leaves',leaves)
    t=tails();costs=[]
    for field,v in zip(['P','W'],groups):
        costs.append(list(map(ceil,v+[t])))
        print('LOSS',bits,field,*[x.str(14) for x in v+[t]],'=>',*costs[-1],sum(costs[-1]))
    return costs
def minval(v):
    x=v[0]
    for y in v[1:]:x=x.min(y)
    return x
def finish(base,costs,bits):
    ctx.prec=bits
    body=base.split('REPORT out/totals.log\n')[1].split('REPORT ')[0]
    assert body.count('PASS dual precision')==1
    bands=[line for line in body.splitlines() if line.startswith('scaled bands 1 1000 ')]
    assert len(bands)==2
    fees=list(map(B,toks(bands[bits==512])[4:]))
    assert len(fees)==8 and all(x>B(3103)/10**9 for x in fees)
    rows=[list(map(int,l.split()[2:])) for l in body.splitlines() if l.startswith(f'CAP {bits} ')]
    assert [r[0] for r in rows]==[1030,1020,1010,1000]
    P,W=map(sum,costs);out=[]
    for i,j,F,D,H,R,T,G,N,X,Z in rows:
        k=(B(j)**2-10**6)/(4*10**6)
        assert j==i+10 and F-D-H-R-T==G and X==floor((B(N)/10**9)/k**2) and Z==G+X
        Y=floor((B(3103)/10**9)/k**2)
        assert G>=9692 and Z>=326035 and N>=108308
        assert G>P+3*W and Y>P
        v=[i,j,Z,N,Y,P,W,Y-P,Z+Y-P-W,Z+Y-P-3*W,N+3103]
        assert v[-2]>300000
        print('CLOSED',bits,*v);out.append(v)
    print('MIN',bits,*[min(r[j] for r in out) for j in [-4,-3,-2,-1]])
    return out
if __name__=='__main__':
    base=Path(sys.argv[1]).read_text()
    results=[]
    for b in [256,512]:
        c=collect(Path(f'cap-{b}.txt').read_text(),b)
        results.append((c,finish(base,c,b)))
    assert results[0]==results[1]
    print('PASS dual-precision SM closure')
