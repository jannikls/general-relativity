from benchmarks import rows
import sys
import samples
from core import ctx,C,R
for s in ['.896915','.897667','.898955','.89951','.9','.999']:
    k=int(s[1:].ljust(6,'0'))
    print('checking',s,flush=True)
    ctx.prec=840
    try:
        table=samples.sample(k)
    except AssertionError:
        if s!='.999':raise
        print('outside sample range, standard settings rejected the endpoint')
        continue
    u,_,b,_=rows[s,5,1]
    w,_,d,_=rows[s,6,1]
    for j,z in enumerate([u,w,b,d,b+d]):
        x=C(*table[1+3*j:3+3*j])
        assert x.contains(z) and R(table[3+3*j]).contains(abs(z)),(z,x)
    assert R(table[-1]).contains(abs(w-u))
    print('enclosed',*table)
