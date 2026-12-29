"""Generate independent solver jobs. Only pressure coordinates come from the panel table."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import sys
getcontext().prec=95
threshold=D("0.010485125355808154923292571600749963167234116615537801365")
def jobs():
    for order in (248,320):
        for i in [-1,0,1]:
            yield threshold+i*D('1e-41'),order,'min',0
    for t in (D('.0106'),threshold,D('.00014'),D('.005'),D('.00001')):
        yield t,260,'check',7
        for sign in (-1,1):
            if t==D('.0106') and sign==1:continue
            yield t+sign*D('1e-9'),110,'s',5
    yield D(0),114,'check',5
    for line in (Path(__file__).resolve().parent.parent/'curve.tsv').read_text().splitlines()[1:]:
        a,b=map(D,line.split()[:2])
        yield (a+b)/D(2*10**9),94,'s',4
if __name__=='__main__':
    for i,job in enumerate(jobs()):
        print(i, *job)
