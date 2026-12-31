"""Re-integrate finite decimal tables. Nothing here bounds modeling or discretization error."""
from pathlib import Path
import hashlib,sys
from flint import arb,ctx
base=Path('data')
digests={b:a for a,b in (s.split() for s in Path('inputs.sha256').read_text().splitlines())}
def run(tag):
    data={}
    for path in sorted(base.glob(tag+'_4_[np].txt')):
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest==digests[path.name]
        print('input',path.name,digest)
        for ln in path.read_text().splitlines():
            if ln.startswith('# a='):assert ' bad=0 ' in ln
            if ln.startswith('# mu '):
                xs=ln.split()[2:]
                assert len(xs)==19
                assert all(abs(float(x)-float((arb.pi()*i/36).cos()))<1e-14 for i,x in enumerate(xs))
            if ln.startswith('Q2 '):
                _,m,*v=ln.split()
                assert int(m)%2==0 and len(v)==19
                data[int(m)//2]=list(map(arb,v))
    pi=arb.pi()
    rm=1-(1-arb(tag)**2).sqrt()
    assert sorted(data)==list(range(-50,61))
    for N in [18,36]:
        # Integrate even Chebyshev interpolant on [0,1] via DCT-I
        weights=[sum((pi*j*k/N).cos()*(1 if k in [0,N] else 2)/(1-k*k) for k in range(0,N+1,2)) * (1 if j in [0,N//2] else 2)/N for j in range(N//2+1)]
        assert sum(weights).contains(1)
        tot=arb(0)
        for m,v in sorted(data.items()):
            val=-8*pi*rm*sum(x*y for x,y in zip(weights,v[::36//N]))
            tot+=val
            if m in [0,1,2,3,5,8,10,12,14,16,18,19,20,21,22,24,25,26,30,40,50,60]:
                print('ARCHIVE',tag,N,m,val.str(11),tot.str(15))
for bits in (256,512):
    ctx.prec=bits
    print('precision',bits)
    for tag in ['0.9','0.99']:run(tag)
