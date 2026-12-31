"""Read the preserved text and source declarations. No compiler or numerical library is invoked."""
from pathlib import Path
from hashlib import sha256
import re
assert __debug__
def lines(key): return Path('logs',key+'.txt').read_text().splitlines()
for group,expected,passes in [('arb',186,8),('floor',28,10),('toron',28,2),('entropy',7,6)]:
    first=None
    for host in 'ABC':
        rows=lines(group+'_'+host)
        assert len(rows)==expected and sum('PASS' in x for x in rows)==passes
        result=[re.sub('^PASS seconds .*','PASS',x.replace('run-'+host,'run')) for x in rows if x not in ('arm64','x86_64')]
        if first is None: first=result
        assert first==result
    print(group,'3 matching records,',expected,'lines per run')
assert lines('matrix')[0]=='precision 384'
assert sum(s.startswith('PASS matrix') for s in lines('matrix'))==4
assert lines('bounds')[-1].startswith('PASS independent')
print('4 matrix profiles and independent controls recorded')
src='\n'.join(path.read_text() for path in Path('lean').glob('*.lean'))
assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide)\b',src)
names=re.findall(r'^theorem (\w+)',src,re.M)
entries=[s for s in lines('lean') if 'depends on axioms' in s]
assert len(names)==len(entries)==len(set(names))==25
assert sorted(names)==sorted(x.split("'")[1].split('.')[1] for x in entries)
assert all(x.endswith(('[propext]','[propext, Classical.choice, Quot.sound]')) for x in entries)
assert sum('version 4.37.1' in x for x in lines('lean'))==4
assert sum('Mutant.lean:' in x and 'error:' in x for x in lines('lean'))==8
for job,m in [('lean',8),('numerical-mutations',12)]:
    failed=[x for x in lines(job) if x.startswith('REJECTED ')]
    assert len(set(failed))==len(failed)==m
    if job!='lean': assert all('assert ' in x for x in failed)
print('25 declarations and axiom lists matched. Recorded rejections 8 and 12')
for label,count,replicas in [('primary',12,12),('control',8,8)]:
    rows=Path('logs',label+'.txt').read_bytes().splitlines(keepends=True)[2:]
    assert len(rows)==count*replicas
    chosen=sorted(x for x in rows if x.split()[2]==b'0')
    assert len(chosen)==count
    h=sha256(b''.join(chosen)).hexdigest()
    assert h+'  now.txt' in lines('sample') and h+'  before.txt' in lines('sample')
    assert 'MATCH '+str(count)+' complete ladder rows' in lines('sample')
    print(label,len(rows),'rows,',count,'sorted replica-zero rows match both digests')
for f in Path('.').rglob('*.md'):
    for path in re.findall(r'\]\(([^)]+)\)',f.read_text()):
        if '://' not in path:assert (f.parent/path.split('#')[0]).is_file(),(f,path)
print('PASS text, identifiers, replay hashes and document paths')

