if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Recheck coverage, normalizations and the outward endpoints in the report."""
__author__ = "Jannik Schilling"
from fractions import Fraction as Q
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from metric_checks import check_norms,serialize
from ads4_vac_covariant import check

def endpoints(s):
    l,r,k=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s).groups())
    check(l<=r)
    return Q(l,10**k),Q(r,10**k)
def run():
    check_norms()
    check(Path('geon_h2.json').read_text()==serialize(),'metric mismatch')
    print('Quadratic geon metric PASS')
    rows=Path('certificate.txt').read_text().splitlines()
    buckets={}
    for row in rows:
        t=row.split()
        if t[0]=='tau':
            p=int(t[1].split('/')[1])
            buckets[p]=a={}
        if t[0]=='E': a[int(t[1])]=endpoints(t[2])
        if t[0]=='moment': a['gain']=endpoints(t[2])
    E7=[]; E9=[]
    for p,x,y,z in [(64,3768026,21,6459572),(32,15058148,340,25815511),(16,60010116,5381,102898883)]:
        a=buckets[p]
        e7=tuple(sum(r) for r in zip(a[2],a[4]))
        check(e7==(Q(x,10**10),Q(x+2,10**10)))
        check(a[5]==(Q(y,10**10),Q(y+1,10**10)))
        check(a['gain']==(Q(z,10**9),Q(z+1,10**9)))
        check(a[0][0]>Q(27,4) and a[1][1]<Q(105,64))
        E7.append(e7)
        E9.append(a[5])
    for shell in [E7,E9]:
        for before,after in zip(shell,shell[1:]):
            check(before[1]<after[0])
    print('Printed shell bounds and strict transfer PASS')
if __name__=='__main__': run()
