"""Two separate integrations. Midpoint diagnostics only, no enclosure claim."""
from stable import *
import json, resource, time, flint
ctx.threads=1
rows=json.load(open("grid.json"))
job,n=map(int,sys.argv[1:3])
if not (0<=job<n and job<len(rows) and len(sys.argv)>3):
    raise ValueError('expected a nonempty partition and at least one precision')
for bits in map(int,sys.argv[3:]):
    ctx.prec=bits
    for i,tag,a,c,w,l,m in rows:
        if i%n!=job: continue
        start=time.monotonic()
        A=q(a); Q=q(c) if c else (q("99/100")-A*A).sqrt()
        r=ident(A,Q,q(w),arb(l),m)
        rec={key:r[key].mid().str(48,radius=False) for key in ('flux','Tph','Tx','ratio','thermal','Jx','N','cc','wr','Ai')}
        rec.update(i=i,tag=tag,prec=bits,tails=r['err'],rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   flint=flint.__version__,seconds=round(time.monotonic()-start,3))
        print(json.dumps(rec),flush=True)
