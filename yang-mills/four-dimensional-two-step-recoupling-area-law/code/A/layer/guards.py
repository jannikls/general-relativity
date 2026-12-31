"""Domain checks for the imported low-layer estimates. Run after lower.sh."""
import sys,os,subprocess,hashlib,struct,json
from pathlib import Path
sys.path.insert(0,'bin/v3/interval')
import islice as I
from flint import ctx,arb as A
C=I.cert2
assert ctx.prec==int(os.environ['BITS'])
subprocess.run([sys.executable,'-B','bin/shells.py','2','12','bin/shells2.json'],check=True,stdout=subprocess.DEVNULL)
def s6(x):
    return C.hi(sum(C.shell('shells2.json',x,None,e,1) for e in (6,8,10,12))+C.tail(x,('t',2),14,1))
assert A(35)*A('2.08')**34/A.fac_ui(34)/(1-A('2.08')*36/(35*35))<A('1e-20')
assert 1/A(4)-1/(6+A('1.248')**2/8)<A('.09')
assert A('1.2')*(-A('.09')*(A('1.248')**2-A('1.04')**2)/2).exp()>A('1.17')
assert (2/A('1.17').log()).__pow__(2)*(-A(2)).exp()<23
for p in sorted(Path('inputs').glob('sums_*.json')):
    t=json.loads(p.read_text())
    b=A(t['b'])
    assert b<=A('2.081')
    m=t['NM']
    series=list(I.weights(b))+[C.U(2*b)[0]]
    h=hashlib.sha256()
    for seq in series:
        for i,v in enumerate(seq[:m+1]):
            z=v*(i+1)
            w=float(z.mid())
            if w:assert abs(z-A(w))<A('1.01')*abs(z)/2**53
            else:assert z.is_zero()
            h.update(struct.pack('<d',w))
    if t['EC']==10:
        r=s6(b*A('1.2'))/s6(b)
        assert r>3 and 6+A('6.2')*r>12+(23*r).sqrt()
        assert A(str(t['ncut']))<A('1e-6')
        assert b+A(8)*C.U(b)[0][1]**5<A('1.05')
        print('derivative',t['b'],int((1000*r).lower().floor().unique_fmpz()))
    print('weights',t['b'],m,h.hexdigest())
