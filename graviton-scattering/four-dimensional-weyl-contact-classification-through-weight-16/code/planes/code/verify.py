"""Cross-check both archived witness sets, Lean declarations, diagnostics and local report links."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re,json,sys
from flint import fmpz_mat,ctx
ctx.threads=1
def checkfile(p):
    assert p.is_file() and p.stat().st_size,p
    return p.read_text()
def part(rows):
    return int(fmpz_mat(rows).rank()) if rows else 0
def inspect(site):
    root=Path('evidence')/site
    summary={}
    totals=[]
    for w,n,tbl in json.loads(checkfile(root/'chars.json')):
        assert tbl==tbl[::-1] and len(tbl)==n+1
        if w==18 and n>5: continue
        for b,D in enumerate(tbl[:n//2+1]):
            if not D:continue
            d=json.loads(checkfile(root/f'm{w}_{n}_{b}.json'))
            assert d['key']==[w,n,b] and D==d['D']
            for name in ['generic','growth']+(['legacy'] if w==14 else []):
                m=d[name]
                assert part(m['rows'])==len(m['tags'])==len(m['rows'])
                if len(m['rows'])==D: assert fmpz_mat(m['rows']).det()==int(m['det'])!=0
            assert len(d['generic']['rows'])==D
            R=len(d['growth']['rows'])
            assert D-R==part(d.get('null',[]))
            summary[w,n,b]=(1+int(2*b!=n),D,R,len(d['legacy']['rows']) if w==14 else '-')
    assert len(summary)==len(list(root.glob('m*.json')))==48
    return summary
A=inspect('seed37')
assert A==inspect('seed73')
P=Path('code')
decs=re.findall(r'^theorem (\w+)',checkfile(P/'Cert.lean'),re.M)
rep=checkfile(Path('logs/formal/accepted.log'))
assert len(decs)==111 and all(rep.count("'Rigid."+d+"'")==1 for d in decs)
assert 'sorryAx' not in rep
assert re.search(r'38 of 38 changed statements rejected',checkfile(Path('logs/formal/lean.log')))
for site in ['formal','repeat','seed37','seed73']:
    assert 'Replay' in checkfile(Path('logs')/site/'replay.log')
print('weight','n','barred','copies','dimension_per_copy','growth_rank_per_copy','legacy14_per_copy',sep='\t')
for key,v in A.items():print(*key,*v,sep='\t')
