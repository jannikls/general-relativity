"""Optional cross-platform repeat on the east deck."""
from verify import *
a=parse('east',512)
jobs['east']=('linux-b','field',10,[512])
logname['east']='repeat'
b=parse('east',512)
assert a.keys()==b.keys()
ctx.prec=512
assert all(v and b[k] and len(v)==len(b[k]) for k,v in a.items())
print('Matched keys',len(a),'identical output rows',sum(v==b[k] for k,v in a.items()))
for k,v in a.items():
    # Ignore trial residuals, orders and error totals. Compare outward budget rounding.
    assert len(v)==15+10*num(*k[:2])
    for i,(u,w) in enumerate(zip(v[5:],b[k][5:])):
        rnd=ceil if i%(1+num(*k[:2]))==0 else floor
        assert rnd(B(u))==rnd(B(w)),(k,i,u,w)
print('PASS cross-host agreement of individual outward micro-unit budgets')
