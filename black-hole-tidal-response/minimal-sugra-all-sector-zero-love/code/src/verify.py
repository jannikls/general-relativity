"""Certificate consistency checks. Run at package root."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from pathlib import Path
import re
import hashlib
from flint import arb,ctx
ctx.prec=256
sealed=set()
for entry in Path('SHA256SUMS').read_text().splitlines():
    digest,name=entry.split('  ',1)
    path=Path(name)
    assert not path.is_absolute() and '..' not in path.parts and path not in sealed
    assert path.is_file() and not path.is_symlink() and hashlib.sha256(path.read_bytes()).hexdigest()==digest,path
    sealed.add(path)
assert len(sealed)==94
messages=[]
successful=[]
for f in sorted(Path('lean').glob('*.lean')):
    name=f.stem
    src=f.read_text()
    log=Path('logs',('lean_breaker' if name=='Breaker' else name)+'.log').read_text()
    assert log.endswith(name+' status 0\n')
    assert not re.search(r'\b(sorry|axiom|admit|sorryAx)\b',src+log)
    names=re.findall(r'^theorem (\w+)',src,re.M)
    reports=re.findall(r"^'Audit\.(\w+)' depends on axioms: \[([^\]\n]+)\]$",log,re.M)
    assert len(reports)==log.count('depends on axioms:') and sorted(names)==sorted(k for k,_ in reports)
    for _,ax in reports:
        assert set(ax.split(', ')) <= {'propext','Classical.choice','Quot.sound'}
    successful.extend(names)
assert len(successful)==len(set(successful))==99
messages.append('Lean 99 distinct names and 99 standard axiom reports PASS')
count=0
for f in Path('logs/rejected').glob('*.lean.txt'):
    name=f.name.split('.')[0]
    n=f.read_text().count('theorem mutant_')
    log=Path('logs',name+'.log').read_text()
    assert log.endswith(name+' status 1\n')
    assert n==log.count('error:')==len(re.findall('error: (?:ring failed|unsolved goals)',log))
    count+=n
assert count==24
messages.append('24 proof rejections PASS')
# Cross-check labels, numerical bounds and signs, including consistent bad copies.
table=Path('TWO_CENTER_AND_DOUBLE_BUBBLE.md').read_text().replace('−','-')
bounds={mode:(arb(a),arb(b)) for mode,a,b in
        re.findall(r'^\| (\(\d,\d\)) \| \[([^,]+), ([^\]]+)\] \|$',table,re.M)}
assert len(bounds)==4
values=[]
for h in ('arm','x86a','x86b'):
    raw=Path('logs',h+'.log').read_text()
    assert raw.count('\nPASS\n')==2 and all('0.9.0 '+str(p)+' 1' in raw for p in (256,512))
    assert raw.count('parity K=0')==12 and raw.count('GH scalar density identity samples PASS')==2
    # Split only on a standalone final PASS (the GH line also ends in PASS).
    blocks=raw.split('\nPASS\n')
    assert len(blocks)==3 and not blocks[-1]
    for bits,block in zip((256,512),blocks):
        data=block.splitlines()
        assert len(data)==15 and data[0].endswith(' 0.9.0 '+str(bits)+' 1')
        expected=[(2,0),(3,0),(2,2),(3,2),(4,2),(4,4)]
        assert data[1:7]==[str(m)+' exact coefficient residual zero, parity K=0' for m in expected]
        for t,line in zip((arb(5)/4,arb(2),arb(3)),data[7:10]):
            sample=re.fullmatch(r't (\S+) d/M (\[.*?\]) k_mid (\[.*?\])',line)
            ratio=4*(3*t*t+1)/(9*t*t*(t*t-1))
            assert sample and arb(sample[1]).overlaps(t)
            for printed,truth in zip(sample.groups()[1:],(ratio,-ratio**4/16)):
                ball=arb(printed)
                assert ball.is_finite() and ball.rad()<arb('1e-20') and ball.overlaps(truth)
        assert data[10]=='GH scalar density identity samples PASS'
        for mode,line in zip(((1,1),(2,1),(3,3),(3,1)),data[11:]):
            assert line.startswith(str(mode)+' N 7 FP ')
            low,high=bounds[str(mode).replace(' ','')]
            fp,norm=map(arb,re.fullmatch(r'.* FP (\[.*?\]) D (\[.*?\]) K_lo .*',line).groups())
            fp0,d0={(1,1):(arb(0),arb(4)),(2,1):(arb(-23)/11520,arb(4)/3),
                    (3,3):(arb(-2673)/224000,arb(32)/5),(3,1):(arb(151)/2016000,arb(32)/75)}[mode]
            assert fp.overlaps(fp0) and norm.overlaps(d0) and max(fp.rad(),norm.rad())<arb('1e-10')
            left,right,width=map(arb,re.fullmatch(r'.* K_lo (\[.*?\]) K_hi (\[.*?\]) width (\[.*?\])',line).groups())
            assert low<left and left<right and right<high
            assert (high<0 if mode==(2,1) else low>0)
            assert width>0 and width<arb('1e-19') and width.overlaps(right-left)
    lines=[line.split('K_lo')[1] for line in raw.splitlines() if 'K_lo' in line]
    assert len(lines)==8
    values.extend([lines[:4],lines[4:]])
assert all(v==values[0] for v in values)
messages.append('six matching runs, each with 10 modes, 3 moduli and GH density tests PASS')
for f in Path('.').glob('*.md'):
    for path in re.findall(r'\]\(([^)]+)\)',f.read_text()):
        if path.startswith('https://') or path=='SHA256SUMS':continue
        assert Path(path).exists(),(f,path)
assert not Path('.staged.md').exists()
messages.append('internal links and staging check PASS')
print(*messages,sep='\n')
