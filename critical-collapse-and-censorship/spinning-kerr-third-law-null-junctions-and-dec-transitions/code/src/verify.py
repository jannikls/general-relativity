"""Check archived certificates from the package root. Replay is separate."""
from pathlib import Path
from decimal import Decimal as D
import re
if not __debug__:
    raise RuntimeError("Enable assertions")
def read(name):return Path(name).read_text()
# Archive integrity only. Stage and verify the manifest separately after changes.
import hashlib
manifest = {name: digest for digest,name in
            (line.split("  ",1) for line in read("SHA256SUMS").splitlines())}
for name in ("lean","negative","arb","isolated","interval-controls","junction",
             "kerr","constraints","stress","profile","symbolic","stress-general","geometry","columns"):
    entry = "./evidence/"+name+".txt"
    if hashlib.sha256(Path(entry).read_bytes()).hexdigest() != manifest[entry]:
        raise RuntimeError("Archive mismatch " + entry)
names=set()
for mod,ns,num in [('Shell','Junction',40),('Flux','Flux',34),('Patch','Patch',16)]:
    source=read('lean/'+mod+'.lean')
    assert not re.search(r'\b(axiom|admit|sorry|unsafe)\b',source)
    keys=re.findall(r'^theorem (\w+)',source,re.M)
    assert len(set(keys))==len(keys)==num
    names.update(ns+'.'+k for k in keys)
lean=read('evidence/lean.txt')
assert 'version 4.37.1' in lean and 'error:' not in lean
assert len(names)==90 and names==set(re.findall("^'([^']+)' depends on axioms",lean,re.M))
assert lean.count('[propext, Classical.choice, Quot.sound]')==90
bad=read('evidence/negative.txt')
assert not re.search('ambiguous|unknown identifier|unexpected token|maximum number of heartbeats|timeout',bad,re.I)
errors=list(map(int,re.findall(r'^Mutants.lean:(\d+):\d+: error',bad,re.M)))
rows=read('lean/mutations.txt').splitlines()
assert len(errors)==len(rows)==lean.count('REJECT ')==24
for line,row in zip(errors,rows):
    start,end,name,*_=row.split()
    assert int(start)<=line<=int(end) and 'REJECT '+name+'\n' in lean
    assert 'theorem mutant_'+name+' ' in read('lean/Mutants.lean')
print('PASS 90 Lean axiom reports and 24 mutation ranges')
def lb(entry):
    mid,err=entry.split(' +/- ')
    return D(mid)-D(err)
for host in ('arb',):
    data=read('evidence/'+host+'.txt')
    parts=re.split(r'FLINT [0-9.]+ bits=(\d+) u_cells=512 t_cells=2048 workers=\d+\n',data)
    assert parts[1::2]==['256','512']
    for block in parts[2::2]:
        limits=[D(t) for t in ('.01579512','8.76','.169','0.723','0.930')]
        values=[lb(t) for t in re.findall(r'_lower=\[([^\]]+)\]',block)]
        assert len(values)==5 and all(v>l for v,l in zip(values,limits))
        assert block.count('PASS')==2 and block.count('REJECT')==1
    print('PASS',host,'both precisions, both profiles, failed-mass witness')
for name in ['junction','kerr','profile','stress','constraints']:
    assert 'PASS' in read('evidence/'+name+'.txt')
for f in Path('.').glob('*.md'):
    for path in re.findall(r'\]\(([^ )]+)\)',f.read_text()):
        assert path.startswith('https://') or Path(path.split('#')[0]).is_file(),path
print('PASS internal document targets and symbolic log presence')

assert 'PASS isolated\ncontrols exit=0' in read('evidence/controls.txt')
assert len(re.findall(r'^Single.lean:\d+:\d+: error',read('evidence/isolated.txt'),re.M))==24
assert read('evidence/symbolic.txt').count('exit=0')==7
assert read('evidence/interval-controls.txt').endswith('PASS interval controls\n')
assert 'gradF2-gradF1 -3271279393112064/91009057767790625' in read('evidence/junction.txt')
assert 'trace jump = -3*sqrt(2)/16 + 45*sqrt(31)/248' in read('evidence/stress.txt')
assert 'PASS conservation' in read('evidence/stress-general.txt')
assert 'affine length 96391/189100' in read('evidence/profile.txt')
assert 'pressure=0' in read('evidence/geometry.txt')
for prec,block,new,old in zip(parts[1::2],parts[2::2],('0157951230401','0157951230408'),('16962330109','16962332833')):
    assert 'bits='+prec+' exit=0' in block
    assert 'COMPARISON M=1/2 u=1/4 REJECT minus_m_lower=' in block
    for v,l in zip(re.findall(r'_lower=\[([^\]]+)\]',block),('.'+new,'8.76256944189','.'+old,'.72357051604','.93035017209')):
        assert lb(v)>D(l)
lines=read('evidence/columns.txt').splitlines()
assert len(lines)==1024
for i,line in enumerate(lines):
    assert line.startswith(('exterior' if i<512 else 'comparison')+' '+str(i%512)+' ')
    m,q=map(lb,re.findall(r'\[([^\]]+)\]',line))
    assert m>D('.0157951230408' if i<512 else '.16962332833')
    assert q>D('8.76256944189' if i<512 else '.72357051604')
print('PASS exact signed witnesses, reported decimal bounds and all 512-bit column records')
for name,digest in manifest.items():
    if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=digest:
        raise RuntimeError('Archive mismatch '+name)
print('PASS all listed file digests')

assert read('evidence/python-controls.txt').endswith(
    'PASS 18 corrupt executions, 6 positive controls, 12 optimized refusals, 2 signs, 3 evidence changes\n')
assert read('evidence/printed.txt').endswith('PASS 2169 of 2169 printed numeric tokens\n')
print('PASS adverse tests and print reconciliation records present')
