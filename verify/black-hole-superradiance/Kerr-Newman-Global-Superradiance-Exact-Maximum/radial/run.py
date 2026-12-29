if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
import csv,os,sys
from pathlib import Path
from fractions import Fraction
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
BASE=ROOT.parent/"flux"
def need(ok,msg):
    if not ok: raise ValueError(msg)
def source(name):
    need(name in ('kn_exact_cert','refine',),'name')
    s=Path(name+'.cpp').read_text()
    for header in ['flux.hpp','peak.hpp','match.hpp','refined.hpp','exterior.hpp']:
        tag='#include "'+header+'"'
        if tag in s:s=s.replace(tag,Path(header).read_text())
    return s
def rows():
    return list(csv.DictReader((BASE/'open.csv').read_text().splitlines()))
def args(name):
    jobs=[[] for _ in range(16)]
    if name=='kn_exact_cert':
        for k,r in enumerate(rows()):
            i=int(Fraction(r['sigma_over_m_lo'])*256)
            m=int(r['m'])
            for p in range(16):
                jobs[(p+3*k)%16].append(f"{m} {i} {p}")
    elif name=='refine':
        for line in Path('hulls.txt').read_text().splitlines():
            i,p,g=map(int,line.split()[:3])
            if g==0 or i<=103 or i>=116:
                jobs[(p+3*i)%16].append(line)
        for i in range(104,116):
            jobs[i%16].append(f"{i} 0 2 {4096*i} {4096*(i+1)} 0 132 828364 1048576 20971 98567")
    else: raise ValueError(name)
    return ['\n'.join(v) for v in jobs]
