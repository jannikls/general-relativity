"""Replay consistency and coverage checks on the archived logs."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
from pathlib import Path
import re
from flint import arb,ctx
ctx.prec=600
def read(n):
    v=(Path("logs")/(n+".log")).read_text()
    assert "Traceback" not in v and "FAIL" not in v
    return v
ref={}
for host in ('A','B','C'):
    for bits in (256,512):
        s=read(f'{host}-{bits}')
        t=read(f'{host}-roots-{bits}')
        assert s.endswith('PASS\n') and t.endswith('PASS\n')
        machine={'A':'A arm64',
                 'B':'B x86_64','C':'C x86_64'}[host]
        assert s.splitlines()[0]==f'{machine} 0.9.0 bits {bits} threads 1'
        assert t.splitlines()[0]==f'{machine.split()[0]} {bits}'
        # Compare the printed outer enclosures, including decimal rounding.
        edges=[1,12,25,40,52,62,70,76,80,84,87,90]
        plan=list(zip(edges,edges[1:],[48]*8+[52,52,64],[260]*4+[420]*2+[580]*2+[1700]*3))
        rows=re.findall(r'^tile (\d+) (\d+) /100 nodes (\d+) N (\d+) pieces (\d+) K/s\^2 bounds (\[.*?\]) (\[.*?\]) OK$',s,re.M)
        assert [tuple(map(int,r[:4])) for r in rows]==plan
        tiles=[(a,b,n,p) for a,b,n,N,p,lo,hi in rows]
        assert sum(int(r[4]) for r in rows)==712
        for a,b,n,N,p,lo,hi in rows:
            assert int(p)>0 and arb(17)/100<arb(lo)<arb(hi)<arb(28)/100
        values=re.findall(r'^point (\d+) /100 K (\[.*?\]) ln\(mu\*/b\) (\[.*?\]) second match OK$',s,re.M)
        assert [int(r[0]) for r in values]==[1,10,20,30,40,50,60,70,75,80,85,90]
        for a,v,scale in values:
            k=arb(v)
            ratio=k/(arb(a)/100)**2
            assert arb(17)/100<ratio<arb(28)/100 and k.rad()<arb('1e-24')
            assert arb(scale).overlaps(20*ratio/3) and arb(scale).rad()<arb('1e-15')
            assert k.overlaps(ref.setdefault(a,k))
        comp=re.findall(r'^C=\.354 old (\[.*?\]) new (\[.*?\]) factor (\[.*?\])$',t,re.M)
        assert len(comp)==1
        old,new,factor=map(arb,comp[0])
        assert new.overlaps(arb(81)/37120*(arb(177)/500)**5) and old>0
        assert arb('1049.90')<factor<arb('1049.91') and factor.overlaps(new/old)
        assert new.rad()<arb('1e-17') and old.rad()<arb('1e-20')
        for name in ('scalar','vortex'):
            line=next(x for x in t.splitlines() if x.startswith(name))
            balls=re.findall(r'\[.*?\]',line)
            assert len(balls)==4
            x,y,l,r=map(arb,balls)
            if name=='scalar':
                assert arb('1.4108988662557446455')<x<y<arb('1.4108988662557446460') and r<0<l
            else:
                assert arb('-.36937022514645821548')<x<y<arb('-.36937022514645821502') and l<0<r
            assert x.overlaps(ref.setdefault(name+'L',x)) and y.overlaps(ref.setdefault(name+'R',y))
        print(host,bits,'nodes',sum(int(j[2]) for j in tiles),'pieces',sum(int(j[3]) for j in tiles),'12 points and two roots overlap reference')
assert read('electric').count('25 Einstein + 5 Maxwell OK')==15
assert read('electric').count('conicity OK')==12
assert read('odd').count('25 Einstein + 5 Maxwell OK')==3
assert read('running').count('negative definiteness OK')==4
assert read('frame').count('OK')==3
assert 'stationary odd equation OK' in read('fluid')
assert 'central and surface checks PASS' in read('matter')
assert read('mutations').count('REJECT ')==21 and 'PASS 21' in read('mutations')
assert read('lean').count('depends on axioms:')==80 and 'PASS 80' in read('lean')
print('PASS')

