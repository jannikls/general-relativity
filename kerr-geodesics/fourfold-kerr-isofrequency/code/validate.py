"""Printed WBS benchmarks and independent BL integrations. Run sh build.sh first."""
if not __debug__: raise RuntimeError("Run without -O")
from kerr_3freq import orbit, mp
from hunt_triple import SPIN,TARGET
from concurrent.futures import ThreadPoolExecutor
import csv, subprocess

def rel(x,y):return max(abs(a/b-1) for a,b in zip(x,y,strict=True))
def benchmarks():
    jobs=[]
    with open('wbs.txt') as f,open('wbs.csv','w') as out:
        wr=csv.writer(out)
        wr.writerow('id x Or Ot Op relative_error'.split())
        for i,line in enumerate(f):
            p,e,angle,r,t=map(mp.mpf,line.split())
            a=mp.mpf('.7')
            x=mp.sin(angle)
            ref=(r,t,mp.mpf('.14'))
            model=orbit(a,p,e,x)
            o=model[0]
            assert all(abs(v-b)<tol for v,b,tol in zip(o,ref,map(mp.mpf,['5e-16','5e-14','5e-14'])))
            assert rel(o,ref)<mp.mpf('3.1e-13')
            if i%2:assert rel(o,prev)<mp.mpf('1e-13')
            prev=o
            name='WBS'+str(i//2+1)+'AB'[i%2]
            wr.writerow([name]+[mp.nstr(v,32) for v in (x,*o,rel(o,ref))])
            jobs.append((name,a,model,'.02',35))
    assert len(jobs)==6
    return jobs

def integrate(job):
    name,a,(o,u,g,c,r),h,digits=job
    args=' '.join(map(str,[a,*c,r[1],h]))+'\n'
    s=subprocess.run(['./geodesic'],input=args,capture_output=True,text=True,check=True)
    half,polar,G,P,A,drift=map(mp.mpf,s.stdout.split())
    U=(mp.pi/half,2*mp.pi/polar,P)
    O=tuple(v/G for v in U)
    err=rel([*O,*U,G,A],[*o,*u,g,r[0]])
    print(name,h,'max relative error',float(err),'drift',float(drift),flush=True)
    assert err<mp.mpf(10)**(-digits) and drift<mp.mpf(10)**(-digits)
    if name.startswith('K'):
        assert rel(O,map(mp.mpf,TARGET))<mp.mpf('1e-50')
    return [name,h]+[mp.nstr(v,61) for v in (*O,*U,G,A,err,drift)]

def run():
    mp.dps=145
    jobs=benchmarks()
    with open('orbits.csv') as f:
        for i,row in enumerate(csv.DictReader(f)):
            a=mp.mpf(SPIN)
            model=orbit(a,*[mp.mpf(row[k]) for k in ('p','e','x')])
            for h in ('.03','.024'):
                jobs.append(('K'+str(i+1),a,model,h,50))
    assert len(jobs)==14
    with ThreadPoolExecutor(4) as pool,open('integration.csv','w') as out:
        wr=csv.writer(out)
        wr.writerow('id step Or Ot Op Ur Ut Up Gamma ra max_relative_error max_drift'.split())
        for row in pool.map(integrate,jobs):wr.writerow(row)
if __name__=='__main__':run()
