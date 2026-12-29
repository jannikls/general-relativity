"""Generate the numerical comparison table. No digits in this file are interval claims."""
from pathlib import Path
from decimal import Decimal as D,getcontext
from csv import reader
def render():
    getcontext().prec=95
    target=Path(__file__).resolve().parent.parent
    intervals=list(reader((target/'curve.tsv').read_text().splitlines(),delimiter='\t'))[1:]
    raw=Path('polished.log').read_text().splitlines()[2:]
    result=['panel\tq\tcentral_n\tsonic_a\ts_numerical\tlambda_s\tpredictor\tdifference\tcertified_radius']
    for i,(r,b) in enumerate(zip(intervals,raw,strict=True)):
        _,_,m,S,H,_,E,_,_=map(D,r)
        tokens=b.split()
        record=dict(zip(tokens[::2],map(D,tokens[1::2])))
        q,s=record['q'],record['s']
        predictor=(S+H*(q*10**9-m))/10**9
        result.append(f"{i+1}\t{q:f}\t{record['n']:.24f}\t{record['a']:.24f}\t{s:.60f}\t{record['ratio']*(1-s):.16f}\t{predictor:f}\t{s-predictor:.10E}\t{E/10**9:f}")
    return '\n'.join(result)+'\n'
if __name__=='__main__':print(render(),end='')
