"""Finite comparison excess. Units in the output are 10^(-14) times F."""
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
def render():
    report=json.loads((root/'evidence/independent.json').read_text())
    rows=[l.split() for l in report['studio']['outputs'][5][1].splitlines() if l.startswith('trace ')]
    trials=(root/'cert/trials').read_text().splitlines()[206:]
    assert len(trials)==len(rows)==59
    lines=['N,block,required_offset,lower_excess,upper_excess']
    for n,(row,t) in enumerate(zip(rows,trials),2):
        i,w,x,h,room,*_=map(int,t.split())
        assert n==i==int(row[1]) and x+h==int(row[2])
        vals=list(map(int,row[3:6]))
        lo,second,_=sorted(vals)
        assert second-lo>2
        block=['radial','marked','remaining'][vals.index(lo)]
        cut=(x+room)*10**11
        s=lo-cut
        if n==5:
            assert s*2000000==983*10**14
            err=0
        else:
            assert s-1>492*10**8
            err=1
        lines.append(f'{n},{block},{cut},{s-err},{s+err}')
    return '\n'.join(lines)+'\n'
if __name__=='__main__':print(render(),end='')
