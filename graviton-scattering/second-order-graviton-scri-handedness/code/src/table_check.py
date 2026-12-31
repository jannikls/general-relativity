"""Read-only comparison with rounded entries in rounding.md."""
import re
from pathlib import Path
from decimal import Decimal as D
from flint import ctx,arb
ctx.prec=620
m=Path('rounding.md')
table=m.read_text().split('### 4.4 Rigorous enclosures')[1].split('**What is enclosed:**')[0]
def display(s):
    s=s.strip().replace('−','-').replace('×10⁻⁶','e-6')
    center=D(s); tol=D(5).scaleb(center.as_tuple().exponent-1)
    return arb(str(center),str(tol))
for row,k in zip([r for r in table.splitlines() if re.match(r'^\| [0-9]',r)],[2,6,10,12,16,18],strict=True):
    label,t,v,imag=row.strip('|').split('|')
    for host in ('arm64','x86_a','x86_b'):
        for build in ('release','sanitize'):
            for bits in (256,512):
                raw=Path(f'logs/{host}/{build}_{bits}_{k:02}.log').read_text()
                values=list(map(arb,re.findall(r'\[[^\]]+\]',raw)))
                for val,rounded in zip(values[:3],[display(t),display(v),-display(imag)]):
                    assert rounded.contains(val),(label,val,rounded)
    print(label,'T2, Re, Im all 12 inside half-unit rounding bins')
