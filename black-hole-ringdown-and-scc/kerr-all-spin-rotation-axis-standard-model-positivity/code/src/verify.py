"""Offline transcript consistency from the root of the finished package. Use python -B."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from pathlib import Path
from worker_history import worker_ok
import re,hashlib,csv
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def get(p):return Path(p).read_text()
def find(pattern,s):return re.findall(pattern,s,re.M)
manifest=get('SHA256SUMS').splitlines()
listed=set()
for line in manifest:
    digest,name=line.split('  ',1)
    assert name not in listed and Path(name).is_file() and sha(name)==digest,name
    listed.add(name)
assert len(listed)==325 and {'src/lean.sha256','src/worker_history.py'}<=listed
old=get('logs/kernel/inherited.log')
new=get('logs/kernel/check.log')
proofs=set()
for log,pattern,n in [(old,False,37),(new,True,6)]:
    assert 'Lean (version 4.37.1,' in log and 'BUILD_OK' in log
    assert 'sorryAx' not in log and 'warning:' not in log
    h=dict((p,x) for x,p in find(r'^([0-9a-f]{64})  (\w+[.]lean)$',log))
    files=[f for f in Path('lean').glob('*.lean') if f.name.startswith('Pole')==pattern]
    assert len(files)==n
    for f in files:
        assert sha(f)==h[f.name],f
        assert not find(r'\b(sorry|sorryAx|axiom|admit|native_decide|guard_msgs)\b',get(f))
        if pattern:proofs.update(find(r'^theorem (\w+)',get(f)))
seen=set()
for p,dep in find(r"^'Polar\.(\w+)' (.*)$",new):
    assert p not in seen
    seen.add(p)
    if dep=='does not depend on any axioms':continue
    a=re.fullmatch(r'depends on axioms: \[(.*)\]',dep)
    assert a and set(a.group(1).split(', '))<={'Classical.choice','propext','Quot.sound'}
assert proofs==seen and len(proofs)==136 and 'KERNEL_OK 136' in new
print('Build, sources and axiom lists agree for 37 inherited modules and 6 new modules with',len(proofs),'theorems')
changes=get('lean/changes.psv').splitlines()
assert len(changes)==44 and 'CONTROL_OK' in new and 'REJECTIONS_OK 44' in new
assert find(r'^Reject.lean:([0-9]+):\d+: error: Tactic .decide. proved that the proposition',new)==list(map(str,range(11,55)))
assert len(find('^is false$',new))==new.count('error:')==44
for j,row in enumerate(changes,1):
    label,x,y=row.split('|')
    assert x!=y and f'rejected {j} {label}\n' in new
# Reconstruct the mutation files from the archived script and exact input.
head=get('src/mutate.sh').split("<<'LEAN'\n")[1].split('\nLEAN\n')[0]+'\n'
for i,n in [(1,'Controls'),(2,'Reject')]:
    lines=[row.split('|') for row in changes]
    text=head+''.join(f'example : ({r[i]}) = true := by decide +kernel -- {r[0]}\n' for r in lines)
    assert hashlib.sha256(text.encode()).hexdigest()+'  '+n+'.lean' in new
print('44 paired tests, both generated file hashes and all rejection lines agree')
for h in ['linuxA','linuxB','arm']:
    p=Path('logs')/h
    for rec in get(p/'worker.sha256').splitlines():
        x,f=rec.split()
        assert worker_ok(f,x),(h,f)
    t=get(p/'ends.log')
    assert t.count('ENDPOINTS_OK')==t.count('\nPASS\n')==2 and t.endswith('ENDS_OK\n')
    for b in ['256','512']:
        assert get(p/b/'gain.txt').count('fail radius')==6
        for n in ['ray','small','wray']:
            assert 'undecided by chart A 0 B1 0 B2 0' in get(p/b/(n+'.txt'))
        for f in ['credit','charges','negative','jobs']:
            assert sha(p/b/(f+'.txt'))==sha(Path('logs/arm/512')/(f+'.txt')), (h,b,f)
    print(h,'listed worker digests, signed rows, angular job boxes and endpoint checks agree')
assert get('logs/arm/repeat.log').endswith('REPEAT_OK\n')
for b in ['256','512']:
    for n in ['rates.txt','ratesb.txt']:
        f=Path('logs/arm/repeat')/b/n
        assert sha(f)==sha(Path('data/replay/arm')/b/n)
        if b=='512':assert sha(f)==sha(Path('data/gravity')/n)
    assert 'boxes 233280 undecided 0' in get(Path('logs/arm/repeat')/b/'tail.txt')
assert get('logs/compare.log').count('affecting positive rates 0\n')==12
assert get('logs/assembly.log').endswith('ASSEMBLY_OK 6\n')
assert get('logs/rational.log').endswith('RATIONAL_OK 6\n')
print('Repeated spin-two rates, archived comparator and six-run audits agree')
# Reconstruct the names of all queried declarations and check the allowed axioms.
names=[]
for file in sorted(Path('lean').glob('*.lean')):
    code=get(file)
    ns=find(r'^namespace (\w+)',code)
    assert len(set(ns))<=1
    names.extend(((ns[0]+'.') if ns else '')+s for s in find(r'^\s*theorem\s+(\S+)',code))
def dependencies(lines):
    out=[]
    for line in lines:
        match=re.fullmatch(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[(.*)\])",line)
        assert match,line
        if match[2]:
            assert set(match[2].split(', '))<={'Classical.choice','Quot.sound','propext'}
        out.append(match[1])
    return out
assert len(set(names))==len(names)==605
assert names==dependencies(get('logs/kernel/dependencies.txt').splitlines())
supp=get('logs/kernel/supplement.log')
assert 'ALL_AXIOMS 605' in supp and 'INDEPENDENT_MUTATIONS_OK' in supp and 'FROM_POWERS_OK' in supp
assert find(r'^Invalid.lean:(\d+):\d+: error: Tactic .decide. proved that the proposition',supp)==list(map(str,range(5,15)))
assert len(find('^is false$',supp))==supp.count('error:')==10
queries=dependencies([s for s in supp.splitlines() if s.startswith("'Covariance.")])
assert len(set(queries))==len(queries)==7 and 'Covariance.exactGain' in queries and 'Covariance.capBound' in queries
for module in ('Covariance.lean','FromPowers.lean'):
    assert sha(Path('checks')/module)+'  '+module in supp
print('605 dependency lists, 10 additional negative tests and 7 supplementary results agree')
total=0
for platform in ('arm','linuxA','linuxB'):
    root=Path('logs')/platform
    log=get(root/'replay.log')
    assert log.endswith('REPLAY_CONFIRMED\n')
    for b in ('256','512'):
        segment,log=log.split(f'{platform} {b} all 20 raw files identical\n',1)
        files=find(r'^([0-9a-f]{64})  ([^/ \n]+\.txt)$',segment)
        assert len(files)==20
        assert {file for h,file in files}=={p.name for p in (root/b).iterdir()}
        for digest,file in files:
            assert sha(root/b/file)==digest
        total+=len(files)
assert total==120
# Fresh replays of the distribution include the nested spin-two workers.
for platform in ('arm','linuxA','linuxB'):
    lines=get('logs/'+platform+'/distribution.log').splitlines()
    assert lines[0]=='Platform '+platform and lines[-1]=='REPLAY_OK'
    for stage in 'GRAVITY CREDIT CONTOUR LEVELS WAVES FOUR NEGATIVE ENDS'.split():
        assert lines.count(stage+'_OK')==1
    assert 'RATIONAL_OK 2' in lines
    if platform=='arm':
        assert 'REPEAT_OK' in lines and 'rates matches' in lines and 'ratesb matches' in lines
    outputs=set()
    sources=set()
    for line in lines:
        if '  ' not in line:continue
        digest,name=line.split('  ')
        if name.startswith('result/'):
            name=name.replace('result/','logs/'+platform+'/')
            outputs.add(name)
        else:
            sources.add(name)
        assert sha(name)==digest,(platform,name)
    assert outputs=={str(p) for b in ('256','512') for p in (Path('logs')/platform/b).glob('*.txt')}
    assert len(outputs)==40
    assert sources=={str(p) for pat in ('src/*.cpp','src/*.py','src/*.hpp','src/*.sh','src/gravity/*.cpp','data/gravity/*') for p in Path('.').glob(pat)}-{'src/verify.py'}
print('Distributed workers, rate inputs and 120 fresh raw output digests agree')
san=get('logs/workers.log')
assert 'RELEASE_OK' in san
assert find(r'^Full gain (\d+) identical$',san)==['256','512']
assert find(r'^(\w+) (\d+) passed$',san)==[(s,b) for s in 'gain gends small wray extra ray matter weyl'.split() for b in ('256','512')]
full=get('logs/gain-sanitized.log')
assert find(r'^ASAN_GAIN_OK (\d+)$',full)==['256','512']
rel=get('logs/release.log')
assert rel.endswith('RELEASE_OK\n') and len(find('^patched c\\+\\+ ',rel))==12
for s in ('warning:', 'runtime error:', 'ERROR: AddressSanitizer', 'UndefinedBehaviorSanitizer:'):
    assert s not in san+full+rel,s
assert get('logs/kernel/sources.log').count('did NOT match')==7
assert get('logs/enclosures.log').count('signed comparisons 470 smallest spare 0 largest 71031 adverse 0')==2
assert len(get('data/ordinary.csv').splitlines())==271
assert len(get('data/signed.csv').splitlines())==471
print('Release, sanitizer, source mutation and signed charge transcripts agree')
print('120 raw files agree with the by-platform replay digests')
assert len(get('data/numeric-tokens.csv').splitlines())==2359
assert 'NUMBERS_OK 2358' in get('logs/numbers.log')
assert len(find('^blocked src/',get('logs/guards.log')))==38
assert set(listed)=={str(p) for p in Path('.').rglob('*') if p.is_file() and str(p)!='SHA256SUMS'}

docs='README COVER_TABLE'.split()
for k in docs:
    for dest in find(r'\]\(([^)]+)\)',get(k+'.md')):
        if dest.startswith(('../','https://')):continue
        assert Path(dest.split('#')[0]).exists(),(k,dest)
for p in Path('.').rglob('*'):
    assert not p.is_symlink() and p.name not in ['.lake','.staged.md','__pycache__'] and p.suffix not in ['.olean','.o','.pyc']
print(len(docs),'documents with valid internal links')
print('VERIFY_OK')
