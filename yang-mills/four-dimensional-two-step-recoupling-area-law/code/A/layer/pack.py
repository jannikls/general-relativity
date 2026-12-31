"""Lossless decimal projection from freshly regenerated layer results."""
import json
from pathlib import Path
from decimal import Decimal as D
def pack():
    
    def read(name):return json.loads(Path(name).read_text(),parse_float=D)
    lines=[]
    def emit(*v):lines.append(' '.join(map(str,v)))
    for f in sorted(Path('inputs').glob('sums_*.json')):
        a=read(f); x=a['b']
        if a['EC']!=10:continue
        b=read('inputs/sums_'+str(D(x)*2).rstrip('0').rstrip('.')+'.json')
        c=read('inputs/corr_'+x+'.json')
        assert b['EC']==8 and a['EC']==10 and D(b['b'])==D(x)*2 and c['b']==x
        assert a['NM']==9 and b['NM']==10 and len(a['blk'])==208
        emit(int(D(x)*1000000),a['ncut'],b['ncut'],*b['Z']['000'][:2],*c['R1'])
        for key in sorted(b['diag']):
            m,e,g=key.split('_')
            if sum(map(int,e))>4:continue
            for v in b['diag'][key]:emit(int(m,2),*e[:2],*g,*v[:2])
        emit(-1)
        for t in range(8):
            m=f'{t:03b}';emit(*a['Z'][m])
            for E in [4,6,8,10]:emit(*a['col'][m+'_'+str(E)])
            assert len(a['str'][m])==16
            for w in a['str'][m]:emit(*w)
            for i in range(7):
                pairs=[(4,4),(4,6)]
                if i in (1,2,4):pairs+=[(2,4),(2,6),(2,8)]
                for r,s in pairs:emit(*a['blk'][f'{m}_{i:03b}_{r}_{s}'][:2])
    
    return '\n'.join(lines)+'\n'
def aux():
    rows=[]
    for b in ['1.05','1.10']:
        a=json.loads(Path('inputs/sums_'+b+'.json').read_text(),parse_float=D)
        assert a['b']==b and a['EC']==8 and a['NM']==9
        rows.append(' '.join(map(str,[int(100*D(b))]+[v for k in ['000','001','011','111'] for v in a['Z'][k][:2]])))
    return '\n'.join(rows)+'\n'
if __name__=='__main__':
    Path('../data/overlaps.txt').write_text(pack())
    Path('../data/aux.txt').write_text(aux())
