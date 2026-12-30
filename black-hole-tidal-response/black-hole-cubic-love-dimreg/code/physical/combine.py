"""Assemble exact predictions before comparing with the continued field solver."""
import sys,json,re
from pathlib import Path
from fractions import Fraction as F
import closed as C, cov
root=Path(__file__).resolve().parents[1]
sys.path.append(str(root/'chart'))
import four
def symmetric(legs):
    factor=(-1)**(sum(t=='B' for t,l,m in legs)//2)
    for t,l,m in legs:
        base=four.tensor((l,m))
        values={v/F(str(base[tuple(k.count(i) for i in range(3))])) for k,v in cov.tensor(t,l,m).items() if v}
        ratio,=values
        factor*=ratio
    return factor*F(str(four.avg(sum(four.weak([f'{t}{l}{m}' for t,l,m in legs])))))
def evaluate():
    groups={};rows=[]
    for row in map(json.loads,(root/'data/sectors.jsonl').read_text().splitlines()):
        line=row['legs'];legs=C.parse(line); W=sum(l for t,l,m in legs)
        scale=1+sum((F(1,l) for t,l,m in legs if t=='B'),F(0))/W
        sym=symmetric(legs)
        ch=''.join(f'{t}{l}' for t,l,m in legs)
        vals=[F(row[s]) for s in 'TVS']
        ms=scale*sym+sum(vals)
        rows.append(dict(legs=line,sym=str(sym),ms=str(ms),scale=str(scale),ratio=str(ms/sym) if sym else None))
        if ch in cov.CH:groups.setdefault(ch,[]).append((cov.invs(ch,legs),[scale,sym,ms,*vals]))
    table={}
    for ch,R in groups.items():
        matrix=[r[0] for r in R];cols=[]
        for i in range(1,6):
            v,ok,full=cov.solve(matrix,[r[1][i] for r in R])
            assert ok and full,ch
            cols.append(v)
        for k,r in zip(cov.CH[ch],zip(*cols)):
            table[ch+' : '+' '.join(k)]=list(map(str,[R[0][1][0],*r]))
    lean=(root/'lean/Exchange.lean').read_text()
    ref={name:vs.replace('(','').replace(')','').split(', ') for vs,name in re.findall(r'⟨(.*?)⟩,?  -- (.*)',lean)}
    assert table==ref and len(ref)==23,(set(table)-set(ref),set(ref)-set(table))
    assert len(rows)==75
    return dict(rows=rows,table=table)
if __name__=='__main__':print(json.dumps(evaluate(),indent=1))
