"""Morin cusp certification on the full map at fixed spin and fixed x."""
if not __debug__: raise RuntimeError("Run without -O")
from certify import arb,arb_mat,ctx,contract,jets,col,csv,SPIN,values
from hunt_triple import ps
from precise import setup,mp

def cross(v,w):
    return [v[i-2]*w[i-1]-v[i-1]*w[i-2] for i in range(3)]
def dot(u,v):return sum(x*y for x,y in zip(u,v))

def system(y):
    o,_,_,c,_=jets(arb(SPIN),y,3)
    J=[r.d for r in o]
    n=cross(*J[:2])
    d=dot(n,J[2])
    v=[b.v/n[1].v for b in n]
    slope=dot(v,d.d)
    bend=dot([t.v for t in v],slope.d)
    H=arb_mat([[z.v.v for z in r.d] for r in c])
    A=arb_mat([[z.v.v for z in r.d] for r in o])
    return values([d.v,slope]),arb_mat([d.v.d[:2],slope.d[:2]]),bend,n[1].v.v,H,A,v,o

def run():
    setup(98)
    x=arb('.85')
    e=mp.mpf('.05646')
    p=ps(mp.mpf(SPIN),e,mp.mpf('.85'))+mp.mpf('.00001186')
    y=[arb(str(p)),arb(str(e)),x]
    for i in range(15):
        f,J,*_=system(y)
        d=J.solve(f)
        y=[(y[j]-d[j,0]).mid() for j in range(2)]+[x]
        if abs(d[1,0])<arb('1e-108'):break
    print(y[0].str(30),y[1].str(30))
    f0,J0,*_=system(y)
    r=arb('1e-92')
    box=[y[j]+arb(0,r) for j in range(2)]+[x]
    f,J,bend,minor,H,A,v,o=system(box)
    assert box[0]>0 and 0<box[1]<1 and 0<box[2]<1
    q,err=contract(f0,J0,J,r)
    assert all(not z.contains(0) for z in (bend,minor,H.det(),J.det()))
    assert f[0,0].contains(0) and f[1,0].contains(0)
    assert all(z.contains(0) for z in (A*col([z.v for z in v])).entries())
    _,_,t,c,roots=jets(arb(SPIN),box)
    E,L,Q=[z.v for z in c]
    assert 0<E<1 and L>0 and Q>0 and t.v>0 and E*(roots[1].v**2+arb(SPIN)**2)>arb(SPIN)*L
    ra,rp,r3,r4=[z.v for z in roots]
    assert ra>rp>r3>1+(1-arb(SPIN)**2).sqrt()>1>r4>0
    print('bend',bend.str(20),'minor',minor.str(20))
    with open('cusp.csv','w') as file:
        w=csv.writer(file)
        w.writerow('p e x Or Ot Op minor detH detSystem bend vp ve vx q_bound correction_bound radius'.split())
        w.writerow([z.str(65) for z in [*box,*[t.v.v.v for t in o],minor,H.det(),J.det(),bend,*[t.v for t in v],q,err,r]])
if __name__=='__main__':run()
