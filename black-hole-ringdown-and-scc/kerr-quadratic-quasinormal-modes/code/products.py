"""Derived tables and coefficient exports."""
from pathlib import Path
import math,json,csv
from decimal import Decimal as D, localcontext
from literature import csvtext
from bernstein import unit,analyze
def records(name):
    return {p.stem:json.loads(p.read_bytes()) for p in Path('records',name).glob('*.jsonl')}
def grid():return {**records('points'),**records('extra')}
def nodes():
    v=grid()
    t={int(j):d for name in ['curve','refine','phase'] for j,d in records(name).items()}
    t[0]=v['0.999'];t[33]=v['0']
    return t
def point_table():
    rows=[['spin','basis','ell','channel','re_lower','re_upper','im_lower','im_upper','abs_lower','abs_upper','arg_lower','arg_upper']]
    for a,d in sorted(grid().items(),key=lambda x:D(x[0])):
        for b in ['Y','S','S5','S6']:
            for c in ['dir','mix','total']:
                v=d[b+'_'+c]
                rows.append([a,b[0],b[1:] or 4,c]+[format(D(k)/10**34,'.34f') if k is not None else '' for p in v for k in (p or [None,None])])
    return csvtext(rows)
def fit_table(coeff):
    rows=[['series','degree','re','im','radius_per_component']]
    for name in sorted(coeff):
        for j,(x,y) in enumerate(zip(*coeff[name])):
            rows.append([name,j,format(D(x)/unit,'.31f'),format(D(y)/unit,'.31f'),'1e-31'])
    return csvtext(rows)
def roots_table(coeff):
    rows=[['test','quantity','index_lo','index_hi','spin_lower','spin_upper','type']]
    with localcontext() as c:
        c.prec=65
        def a(k):
            v=(D(1999).ln()*k/4096).exp()
            return (v-1)/(v+1)
        for robust in [False,True]:
            for name,v in analyze(coeff,robust).items():
                for j,k,t in v['roots']:
                    kind=('rising' if t>0 else 'falling') if 'zeros' in name else ('min' if t>0 else 'max')
                    rows.append(['sensitivity' if robust else 'interpolant',name,j,k,format(a(j)-D('1e-9'),'.9f'),format(a(k)+D('1e-9'),'.9f'),kind])
    return csvtext(rows)
def make():
    d=records('proof')['dct']
    with localcontext() as c:
        c.prec=72
        return {'point_table.csv':point_table(),'chebyshev.csv':fit_table(d['coeff']),'extrema.csv':roots_table(d['coeff'])}
