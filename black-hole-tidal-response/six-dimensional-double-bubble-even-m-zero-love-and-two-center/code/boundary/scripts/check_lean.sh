#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
python3 - "${1:-logs}" <<'CHECK'
import sys,re
from pathlib import Path
def require(ok,where):
    if not ok: raise SystemExit('invalid Lean evidence in '+str(where))
root=Path(sys.argv[1])
for module,size in zip(['Cls','Compact','Elliptic','Obstruction'],[19,38,32,27]):
    src=Path('lean',module+'.lean').read_text()
    names=[module+'.'+n for n in re.findall(r'^theorem (\w+)',src,re.M)]
    file=root/(module+'.audit')
    log=file.read_text()
    rows=re.findall(r"^'([^']+)' depends on axioms: \[(.*?)\]$",log,re.M)
    require(len(names)==len(set(names))==size and sorted(names)==sorted(n for n,_ in rows),file)
    require('version 4.37.1,' in log and not re.search('error:|sorryAx',log),file)
    require(all(set(a.split(', '))<={'Classical.choice','Quot.sound','propext'} for _,a in rows),file)
if root==Path('logs'):
    cases=Path('lean/cases.txt').read_text().splitlines()
    results=(root/'mutations.log').read_text().splitlines()
    require(len(cases)==38 and len(results)==39 and 'version 4.37.1,' in results[0],'mutations')
    for i,case in enumerate(cases,1):
        m,n,x,y=case.split('|')
        require(f'{i} REJECTED {m}.{n} {x} -> {y}' in results,case)
        path=root/'lean'/'mut'/f'Case{i}.log'
        body=path.read_text()
        err=re.findall(rf"^mut/Case{i}\.lean:(\d+):\d+: error: (.*)",body,re.M)
        require(len(err)==body.count('error:')==1 and int(err[0][0])>=4,path)
        require(err[0][1].startswith(('unsolved goals','linarith failed','omega could not prove','Tactic `unfold` failed')),path)
print('Lean reports checked',root)
CHECK
