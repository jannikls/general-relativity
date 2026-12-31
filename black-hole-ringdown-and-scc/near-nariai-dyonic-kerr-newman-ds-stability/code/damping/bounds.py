"""Recheck printed damping bounds using exact rational endpoints."""
import re
from fractions import Fraction as F

def check_damping(out,need):
    limits = {
        'dB/dx upper':(None,'0'), 'dB/da upper':(None,'0'),
        'B lower':('.00272136',None), 'B witness':('.0027265','.002727'),
        'old prescription witness':('0','.000001098'), 'normal gap lower':('.0069',None),
        'Maxwell cap':('0','10'), 'Riemann cap':('0','175'), 'nabla W cap':('0','332'),
        'H1':('0','300000'), 'H0':('0','1e12'), 'I2_xx':('0','1e6'),
        'I2_xy':('0','4e12'), 'I2_yy':('0','1e13'), 'bulk y residual':('1',None),
        'outgoing y residual':('1',None)}
    chunks=out.removesuffix('DAMPING PASS\n').split('precision ')
    need(len(chunks)==3 and chunks[0]=='', 'damping sections')
    for bit,chunk in zip(('192','384'),chunks[1:],strict=True):
        bits,counts,*lines=chunk.splitlines()
        need(bits==bit and counts=='south leaves 362 splits 22', 'south cover')
        fields={}
        for line in lines:
            m=re.fullmatch(r'(.+) \[(\S+) \+/- (\S+)\]',line)
            need(m and m[1] not in fields,'format '+line)
            value,radius=F(m[2]),F(m[3])
            need(radius>=0,'radius')
            fields[m[1]]=(value-radius,value+radius)
        need(len(fields)==27,'damping count')
        for k,(lo,hi) in limits.items():
            a,b=fields[k]
            need((lo is None or F(lo)<a) and (hi is None or b<F(hi)),k)
