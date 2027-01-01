"""Exceptional pair and the outer-axis spin conditions in a regular representative."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import geometry as g
from geometry import A,t,s,C,one,D,lit,Q,json
g.setup((A,one*0,-one),2,4)
for k,L in enumerate(json.load(open('sol22L.json'))):
    data=dict.fromkeys(('att','aff','hts','u1','u2'),0*one)
    for label,i,j,p,q in L:
        assert q==['1']
        w=t**i*s**j
        if label!='att' and i!=j:w+=(-1 if label in ('aff','hts') else 1)*t**j*s**i
        data[label]+=w*sum(Q(y)*A**i for i,y in enumerate(p))
    def cf(label,j):
        return sum(x*s**y*A**l for (i,y,l,*_),x in data[label].terms() if i==j)
    C4=cf('aff',4)
    B3=cf('aff',3)+4*s*C4
    A3=cf('att',3)
    print(k,'axis constant',C4,'A3',A3,'B3',B3)
    assert C4 and not C4.derivative(1) and A3==B3
    assert all(data[f].degrees()[0]<=3 for f in ('att','u1','u2','hts'))
    assert data['att'].degrees()[1]<=3
    # X^tildephi=-C4*(t+s)/(4D); delta-h_iF=g_FF *partial_i X, delta-a_FF=4X
    V=lambda p,k=0:lit(p,0,0,k,('one',0,0))
    at=data['att'];a,b,c=g.a,g.b,g.c
    newap=data['aff']-C4*(t+s)*D**3
    assert newap.degrees()[0]<=3
    tp=V(2*C4*s*g.T*g.U,2)
    sp=V(-2*C4*t*g.T*g.U,2)
    fields=[V(at),V(-at.compose(s,t,*C.gens()[2:])),V(newap),V(data['hts']*(t-a)*(t-c)*(s-a)*(s-c),4),tp,sp,V(data['u1']),V(data['u2'])]
    g.rods(fields)
    assert all(not p.get(('one',0,0)) for p in g.linearize(*fields))
    # r=1/sqrt(t): cross coefficient at order r² in h_rF/(r g_rr)
    newB=B3-2*s*C4
    cross=s*C4
    assert A3-newB-2*cross==0
    print('gauge-corrected 6/6 zero; rods, spin 0,1,2 orders pass; other axis by flip')
