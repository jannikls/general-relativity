if not __debug__: raise RuntimeError("Run without -O")
from cusp import *
from hunt_triple import step
from precise import real
def system4(a,y):
    o,_,_,c,r=jets(a,y,4)
    J=[r.d for r in o]
    n=cross(*J[:2])
    v=[b/n[1] for b in n]
    # scale the determinant by a nonzero minor
    f=dot(v,J[2])
    g=dot([t.v for t in v],f.d)
    h=dot([t.v.v for t in v],g.d)
    k=dot([t.v.v.v for t in v],h.d)
    H=arb_mat([[z.v.v.v for z in r.d] for r in c])
    A=arb_mat([[z.v.v.v for z in r.d] for r in o])
    return values([f.v.v,g.v,h]),arb_mat([f.v.v.d,g.v.d,h.d]),k,n[1].v.v.v,H,A,v,o

def solve(a,y):
    for i in range(20):
        f,J,k,*_=system4(arb(str(a)),[arb(str(t)) for t in y])
        d=mp.matrix([real(t) for t in J.solve(-f).entries()])
        print(i, [float(t) for t in y], [float(t) for t in f.entries()], [float(t) for t in d],flush=True)
        if mp.norm(d)<mp.mpf('1e-75'):return y
        y=step(a,y,d)
if __name__=='__main__':
    setup(155)
    a=mp.mpf(SPIN)
    e,x=map(mp.mpf,['.0564734868183855656955066089526','.85'])
    y=mp.matrix([mp.mpf('1.41948111685995635789332789642'),e,x])
    y=solve(a,y)
    mid=[arb(str(t)) for t in y]
    rad=arb('1e-118')
    box=[t+arb(0,rad) for t in mid]
    f0,J0,*_=system4(arb(SPIN),mid)
    f,J,k,minor,H,A,v,o=system4(arb(SPIN),box)
    assert box[0]>0 and 0<box[1]<1 and 0<box[2]<1
    q,err=contract(f0,J0,J,rad)
    assert all(not z.contains(0) for z in (k,minor,H.det(),J.det()))
    assert all(z.contains(0) for z in f.entries())
    assert all(z.contains(0) for z in (A*col([z.v.v.v for z in v])).entries())
    _,_,t,c,r=jets(arb(SPIN),box)
    E,L,Q=[z.v for z in c]
    ra,rp,r3,r4=[z.v for z in r]
    assert 0<E<1 and L>0 and Q>0 and t.v>0 and E*(rp*rp+arb(SPIN)**2)>arb(SPIN)*L
    assert ra>rp>r3>1+(1-arb(SPIN)**2).sqrt()>1>r4>0
    print('fourth derivative',k.str(20),'minor',minor.str(20))
    with open('swallowtail.csv','w') as file:
        w=csv.writer(file)
        w.writerow('p e x Or Ot Op minor detH detSystem fourth vp ve vx q_bound correction_bound radius'.split())
        w.writerow([z.str(65) for z in [*box,*[t.v.v.v.v for t in o],minor,H.det(),J.det(),k,*[t.v.v.v for t in v],q,err,rad]])
