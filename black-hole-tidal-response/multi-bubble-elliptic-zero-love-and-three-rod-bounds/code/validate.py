"""Audit the archived runs with Decimal, including outward endpoint rounding."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable Python optimization (-O, -OO or PYTHONOPTIMIZE).")

from decimal import Decimal as D
from pathlib import Path
import re
def read(n):
    return Path(n).read_text()
assert 'PASS'==read('logs/exact.log').splitlines()[-1]
src=read('Certificate.lean')
axioms=read('logs/Certificate.log')
assert 'Lean (version 4.37.1,' in axioms
assert not re.search(r'\b(sorry|admit|axiom)\b',src)
assert not re.search(r'warning:|error:|sorryAx',axioms)
names=re.findall('^theorem (\\w+)',src,re.M)
assert len(names)==len(set(names))==89
for n in names:
    assert axioms.count("'Audit."+n+"' ")==1
    line=next(l for l in axioms.splitlines() if l.startswith("'Audit."+n+"' "))
    if 'does not depend on any axioms' not in line:
        assert set(line.split('[')[-1].rstrip(']').split(', '))<={'Classical.choice','propext','Quot.sound'}
errors=read('logs/Mutants.log')
markers={n:src[:src.index('theorem '+n+' ')].count('\n')+1 for n in names}
mutations=read('changes.tsv').splitlines()
seen=set()
for n,old,new in [l.split('|') for l in mutations]:
    i=names.index(n);a=markers[n]; b=markers[names[i+1]] if i+1<len(names) else src.count('\n')+1
    statement='\n'.join(src.splitlines()[a-1:b-1]).split(':= by')[0]
    assert old in statement and old!=new
    assert any(a<=int(k)<b for k in re.findall(r'Mutants.lean:(\d+):\d+: error: (?:unsolved goals|linarith failed)',errors))
    seen.add(n)
assert len(seen)==44
print('89 checked axiom reports, 44 localized mutation failures')
for host in ('arm','linuxA','linuxB'):
    for job in ['arb','breaker']:
        log=read('logs/'+job+'-'+host+'.log')
        runs=re.split(r'^bits (\d+)\n',log,flags=re.M)
        assert runs[1::2]==['256','512']
        for bits,run in zip(runs[1::2],runs[2::2]):
            lines=run.strip().splitlines()
            assert lines[-1]=='PASS' and lines.count('PASS')==1
            assert 'Traceback' not in run and 'FAIL' not in run
            if job=='arb':
                assert [x for x in lines if x.startswith('jets ')]==['jets 240']
                assert [x for x in lines if x.startswith('finite tide period tests ')]==['finite tide period tests 72']
                assert run.count('relative residual balls')==4 and run.count('formal LO')==5
            else:
                assert [x for x in lines if x.startswith('nodes ')]==['nodes 162692']
                panels=[x for x in lines if x.startswith('patch ')]
                assert len(panels)==20
                for index,panel in enumerate(panels):
                    p,i,j=index//4,index//2%2,index%2
                    rho,n=('2',115) if (p,i,j) in {(3,0,1),(4,0,1)} else ('5/2',87)
                    assert re.fullmatch(fr'patch {p} {i} {j} rho {rho} boxes [1-9]\d* order {n}',panel)
                for label,left,right in [('distinct','0.00147681155','0.00147681220'),('alternating','0.00454789899','0.00454790060')]:
                    line,=[x for x in lines if x.startswith(label+' K >=')]
                    bounds=re.findall(r'\[([.0-9e+-]+) \+/- ([.0-9e+-]+)\]',line)
                    (l,r),(width,eps),(h,s)=[tuple(map(D,z)) for z in bounds]
                    assert 0<D(left)<l-r<h+s<D(right) and 0<width-eps<=h+s-(l-r)
            print(host,job,bits,'PASS')
live=read("logs/Live.log").split("LIVE ")[1:]
extra=read("live.tsv").splitlines()
assert len(live)==len(extra)==13
for edit,block in zip(extra,live):
    name,old,new=edit.split("|")
    assert block.splitlines()[0]==name+" "+old+" -> "+new
    assert block.count("Lean (version 4.37.1,")==1
    pos=names.index(name)
    first=markers[name]
    last=markers[names[pos+1]] if pos+1<len(names) else src.count("\n")+1
    assert old!=new and old in "\n".join(src.splitlines()[first-1:last-1]).split(":= by")[0]
    hits=re.findall(r"^Live\.lean:(\d+):\d+: error: (.+)$",block,re.M)
    assert hits and all(first<=int(k)<last and msg in {"unsolved goals","linarith failed"} for k,msg in hits)
assert len(set(e.split("|")[0] for e in extra))==13
print("13 separate failures localized")
print('PASS')
