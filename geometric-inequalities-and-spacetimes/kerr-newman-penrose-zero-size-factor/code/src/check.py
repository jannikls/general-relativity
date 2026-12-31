"""Log, provenance and source checks in a disposable remote copy."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
from pathlib import Path
import re,hashlib
def read(p):return Path(p).read_text()
s=read('formal/Certificate.lean')
names=re.findall(r'^theorem (\w+) ',s,re.M)
assert len(names)==len(set(names))==78
assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide|partial)\b',s)
c=read('logs/Certificate.log')
assert 'Lean (version 4.37.1,' in c and not re.search(r'error:|warning:|sorryAx',c)
assert c.splitlines()[2:]==["'KN."+n+"' depends on axioms: [propext, Classical.choice, Quot.sound]" for n in names]
t=read('formal/Mutants.lean')
rows=read('formal/changes.txt').splitlines()
errors=[int(k) for k in re.findall(r'<stdin>:(\d+):\d+: error:',read('logs/Mutants.log'))]
assert len(errors)==len(rows)==len(read('logs/rejections.txt').splitlines())==26
for row,err in zip(rows,errors):
    n,a,b=row.split('|')
    raw=s[s.index('theorem '+n+' '):].split('\n\n',1)[0].strip()
    assert raw.count(a)==1 and raw.replace(a,b) in t
    assert t[:t.index('theorem '+n+' ')].count('\n')<err
    assert [l.split()[1] for l in t.splitlines()[:err] if l.startswith('theorem ')][-1]==n
print('Lean 4.37.1 declarations',len(names),'standard axiom reports',len(names),'individually located mutations',len(errors))
assert read('logs/controls.txt').count('REJECT ')==26
prefixes=['48fb00ca9d51e0c5','35b74b7e62330e93','dfd141ae298b0d70','3437f28b06ab8157','2b5a3c4fac46db65','063e2b0be41034a3']
for j,p in zip(['0.1','0.15','0.2','0.25','0.305','0.5'],prefixes):
    h=hashlib.sha256(Path('weights/legacy/fam'+j+'.json').read_bytes()).hexdigest()
    assert h.startswith(p)
print('six legacy prefixes verified')
for mode,tag in [('profiles','PROFILE'),('domain','DOMAIN'),('legacy','LEGACY'),('poynting','POYNTING')]:
    cross=None
    for host in ['A','B','C']:
        log=read('logs/'+host+'.'+mode)
        assert 'Traceback' not in log and 'FLINT 3.6.0 python-flint 0.9.0' in log
        if host=='B':
            assert 'virtual KiB cap 1950000' in log and int(re.search('maxrss_kib ([0-9]+)',log)[1])<1950000
        for bits in ['256','512']:assert log.count(tag+' PASS '+bits)==1
        lines=log.split('python-flint 0.9.0\n')[1].split(tag+' PASS 512')[0]
        body=re.sub('seconds [0-9.]+','',lines)
        if cross is None:cross=body
        else:assert body==cross,(host,mode)
    print(tag,'three-host agreement at both precisions')
for f in Path('.').glob('*.md'):
    s='\n'.join(line for line in f.read_text().splitlines() if not line.startswith('    '))
    assert s.count('\\[')==s.count('\\]') and s.count('$')%2==0,f
    for link in re.findall(r'\]\(([^ )]+)\)',s):
        if not link.startswith(('https:','../','#')):assert Path(link.split('#')[0]).exists(),(f,link)
assert not Path('.staged.md').exists()
print('evidence checks PASS')
