"""Refine four crossings in coordinates log(p-p_sep), e, x."""
if not __debug__: raise RuntimeError("Run without -O")
from precise import setup,mp,jac,freq,orbit,constants
from scan import sep
import csv
SPIN='.99999'
TARGET=('.002699949069','.122881800387','.397185344945')
SEEDS=[('.04','.85253086805','4.9095e-5'),('.06','.85','9.0142e-6'),
       ('.07','.8486702497','4.19856e-6'),('.49','.78840774384','5.22e-14')]

def ps(a,e,x,p=None):
    if p is None:p=mp.mpf(float(sep(float(a),float(e),float(x))))
    def f(p):
        c=constants(a,p,e,x,mp.sqrt)
        return c[4]-c[5]
    return mp.findroot(f,(p,p+mp.mpf('1e-8')))

def step(a,y,d):
    p,e,x=y
    s=ps(a,e,x)
    ds=mp.diff(lambda z:ps(a,e+z*d[1],x+z*d[2],s),0)
    return mp.matrix([ps(a,e+d[1],x+d[2])+(p-s)*mp.exp((d[0]-ds)/(p-s)),e+d[1],x+d[2]])

def refine(a,target,seed):
    e,x,g=map(mp.mpf,seed)
    y=mp.matrix([ps(a,e,x)+g,e,x])
    for i in range(18):
        f=freq(a,y)-target
        if mp.norm(f)<mp.mpf('1e-132'):break
        d=mp.lu_solve(jac(a,y),-f)
        y=step(a,y,d)
    assert mp.norm(mp.matrix(orbit(a,*y)[0])-target)<mp.mpf('1e-130')
    return y

def run():
    setup(175)
    a=mp.mpf(SPIN)
    target=mp.matrix(list(map(mp.mpf,TARGET)))
    with open('orbits.csv','w') as out:
        wr=csv.writer(out)
        wr.writerow('p e x E L Q ra rp r3 r4 Ur Ut Up Gamma Or Ot Op Jpex'.split())
        for seed in SEEDS:
            y=refine(a,target,seed)
            o,u,t,c,r=orbit(a,*y)
            j=mp.det(jac(a,y))
            print([float(v) for v in y],float(r[1]-r[2]),float(j),flush=True)
            wr.writerow([mp.nstr(v,155) for v in (*y,*c,*r,*u,t,*o,j)])
if __name__=='__main__':run()
