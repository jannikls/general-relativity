"""Finite PCG64 sample, in source order. Binary64 triples interpreted as rationals.
Decide the exact strict feasibility test in Q(sqrt(k)) using sign and squaring.
Optionally replay reference's numerical grid optimizer on exactly the same triples.
"""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import numpy as np
from fractions import Fraction as Q
import csv,sys,hashlib
from pathlib import Path
from math import sqrt
def sign(a,b,k):
    # sign(a+b sqrt(k)), k>0. Equal-sign terms cannot cancel.
    if b<0: return -sign(-a,-b,k)
    if a>=0: return int(a>0 or b>0)
    return int(b*b*k>a*a)-int(b*b*k<a*a)
def exact(n,p,a,b):
    d=n*n
    h=p+1-d
    q=(p+1)*(d-1)/h
    assert a>0 and b>0 and h>0
    cc=(1+a)*(1+b)
    k=a*b/(d*cc)
    r2=h/(p*d)
    # w0^2=(p+1)/(d*cc)/(1+sqrt(k))^2
    # u0= r * max(0, ((q-1)*sqrt(k)-1)/(1+sqrt(k)))
    U=sign(-1,q-1,k)>0
    A=1+k-(p+1)/(d*cc)
    B=2
    if U:
        A-=r2*(1+(q-1)**2*k)
        B+=2*r2*(q-1)
    test=sign(A,B,k)
    margin=(float(A)+float(B)*sqrt(float(k)))/(1+sqrt(float(k)))**2
    return test,margin
def replay(file):
    raw=Path(file).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==REF
    # Only import the original grid and rel() definition. Ignore the time-based stop.
    ns={}
    exec(raw.decode().split("print('witness'")[0],ns)
    return ns['rel']
REF='24a6b38a1ad2d217fcb81f96265d1db8742b9dc793b83a585e5653a71ec35da0'
if __name__=='__main__':
    rel=replay(sys.argv[1]) if len(sys.argv)>1 else None
    rng=np.random.default_rng(1)
    counts={-1:0,0:0,1:0}
    bad=0
    closest=1.
    print('numpy',np.__version__,'generator',type(rng.bit_generator).__name__,flush=True)
    with open('family.csv','w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['i','n','p.hex','s1sq.hex','s5sq.hex','exact_sign','slack_approx','grid_max'])
        for i in range(1,1163):
            n=int(rng.choice([2,2,3,4,6]))
            p=n*n-1+10**rng.uniform(-1.5,2.5)
            a,b=10**rng.uniform(-2,2,2)
            verdict,m=exact(n,*map(Q,(float(p),float(a),float(b))))
            counts[verdict]+=1
            closest=min(closest,abs(m))
            grid=''
            if rel:
                grid,v,_=rel(n,p,a,b)
                bad+=int(grid>=0)
                if (verdict>0)!=(grid<0):
                    print('DIFFERENCE',i,n,p,a,b,verdict,'slack',m,'grid',grid,'u,b',v,flush=True)
            writer.writerow([i,n,p.hex(),a.hex(),b.hex(),verdict,m,grid])
    print('strict feasibility sign counts',counts,'min |slack| approx',closest)
    print('no KV',Q(counts[-1],1162),'KV',Q(counts[1],1162))
    assert counts=={-1:581,0:0,1:581}
    if rel: print('grid no KV',bad)
