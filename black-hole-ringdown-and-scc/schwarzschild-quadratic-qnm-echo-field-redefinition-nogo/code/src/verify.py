"""Verify an unpacked release from its root using Python's standard library."""
from pathlib import Path
import re, hashlib, json, ast, sys

# Pin the manifest except for this script's own digest to avoid a circular hash.
# Check that digest against this file independently below. Authenticate the full
# SHA256SUMS digest out of band before executing any code from the release.
INDEX = '4cbedc526e4be9240488c61ec44ba4b13615a42b554830ab614f12a7725d42d6'

def require(ok, msg):
    if not ok:
        raise SystemExit('verification failed: ' + msg)

def verify_release():
    require(__debug__, 'run without -O or PYTHONOPTIMIZE')
    manifest = Path('SHA256SUMS')
    require(not manifest.is_symlink() and manifest.is_file(), 'missing or linked manifest')
    raw = manifest.read_bytes()
    index, count = re.subn(rb'^[a-f0-9]{64}  src/verify\.py\n\Z', b'', raw, flags=re.M)
    require(count == 1 and hashlib.sha256(index).hexdigest() == INDEX,
            'unexpected release manifest')
    members = {}
    for line in raw.decode('ascii').splitlines():
        digest, name = line.split('  ', 1)
        require(name not in members, 'duplicate ' + name)
        members[name] = digest
    require(len(members) == 93, 'incomplete manifest')
    allowed = set(members) | {'SHA256SUMS', 'src', 'logs', 'data', 'comparison', 'benchmark'}
    for path in Path('.').rglob('*'):
        require(not path.is_symlink() and str(path) in allowed, 'unexpected entry ' + str(path))
    for name, digest in members.items():
        path = Path(name)
        require(path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == digest,
                'missing or changed ' + name)
    require(Path(__file__).resolve() == Path('src/verify.py').resolve(), 'wrong working tree')
    print('Verified all 93 release files and the pinned inventory.')

verify_release()
def read(n):return Path(n).read_text()
for path in Path('.').rglob('*.py'):
    ast.parse(path.read_text())
for path in Path('.').glob('*.md'):
    for name in re.findall(r'\]\(([^()]+)\)',path.read_text()):
        if not name.startswith('http'):
            require(Path(name).exists(), 'unresolved link '+name)
for path in Path('.').rglob('*'):
    if path.is_file():
        require(path.stat().st_size>0, 'empty file '+str(path))
for name,n in [('Bondi',3),('Radial',28),('Horizon',12),('Coefficients',25)]:
    code=read(name+'.lean')
    log=read('logs/lean_'+name+'.txt')
    require('Lean (version 4.37.1' in log and 'error:' not in log, name+' compiler record')
    require(not re.search(r'\b(sorry|admit|axiom)\b',code),name+' proof source')
    decls=re.findall(r'^theorem (\w+)',code,re.M)
    axioms=re.findall(r"^'[\w.]+\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",log,re.M)
    require(len(decls)==n and sorted(axioms)==sorted(decls),name+' axiom report')
require(read('logs/mutations.txt').count('REJECTED')==5,'five original negative results')
require(read('logs/negative-tests.txt').count('REJECTED')==7,'seven additional results')
print('68 Lean theorem statements matched to saved axiom reports. Negative records: 5 initial, 7 additional.')
coeff=json.loads(read('data/coeff.json'))
require(set(coeff)=={'raw','Q','LQ','regular','scaled'},'coefficient keys')
basis={(i,j) for i,j,_,_ in coeff['raw']}
require(len(basis)==24,'basis')
for name,data in coeff.items():
    pairs={(i,j) for i,j,a,b in data if a and b and all(type(x)==int for x in a+b)}
    require(len(data)==len(pairs)==(13 if name=='Q' else 24) and pairs<=basis,'rows in '+name)
for bits in (256,512):
    log=read('logs/match%d.txt'%bits)
    require(f'precision {bits} outer order 293 inner 850' in log and 'component checks PASS' in log,'component bounds')
    require('PASS 12 decimal places' in log and 'rad [8.12017' in log,'continuous error')
    require(str(bits)+' bits PASS [27.1587499757416231' in read('logs/bernstein.txt'),'control ratios')
print('24/13/24/24/24 coefficient rows. Both precision records agree on the rational bound and strain rounding.')
prev=None
for h in ('runA','runB','runC'):
    p=read(f'logs/{h}_prompt.txt')
    s=read(f'logs/{h}_echo_verified.txt')
    for t in (256,512):
        require(f'precision {t} outer order 293' in p,h+' outer order')
    require(p.count('PASS 12 decimal places')==2 and p.count('27.168194764022')==2,h+' precision sweep')
    rows=re.findall(r'bits (\d+) eps 1e-(\d+) R 1 nodes .*?peak22 (\S+) peak44 (\S+) Rhat ([0-9.]+)',s)
    require(len(rows)==6,h+' sample count')
    for k in ('10','20','40'):
        pairs=[(bits,v) for bits,n,*v in rows if n==k]
        require(sorted(a for a,b in pairs)==['256','512'] and pairs[0][1]==pairs[1][1],h+' peaks')
        require(.1547<float(pairs[0][1][-1])<.1551,h+' ratio')
    if prev:
        require(sorted(prev)==sorted(rows),h+' agreement')
    prev=rows
for f in ['data/profile.npz','data/prompt.npy']:
    require(hashlib.sha256(Path(f).read_bytes()).hexdigest()+'  '+f in read('logs/inputs.txt'),'frozen input '+f)
values=re.findall(r'^order 18 .*Rhat ([0-9.]+)',read('logs/refine.txt'),re.M)
require([format(float(v),'.7f') for v in values]==['0.1549919','0.1548229','0.1548228'],'order 18 values')
print('All 18 base-grid peak pairs agree by radius. Order 18 and frozen data checked.')
peaks = re.findall(r'degree 18 (\d+) (256|512) nine-sample interpolant \[([0-9.]+)',read('logs/peaks.txt'))
require(len(peaks)==6,'interpolation coverage')
for k,v in zip(('10','20','40'),values):
    pair=[(b,x) for n,b,x in peaks if n==k]
    require(sorted(b for b,x in pair)==['256','512'] and all(abs(float(x)-float(v))<2e-10 for b,x in pair),'local peak '+k)
for fn,counts in [('replay_post',(408,348)),('repeat_post',(409,347))]:
    log=read('logs/'+fn+'.txt')
    require(tuple(map(int,re.findall('exact samples ([0-9]+)',log)))==counts,fn+' prompt')
    require('0.47690247' in log and '0.11948689' in log and '11.049738' in log,fn+' controls')
require('0.3155870' in read('logs/isolated.txt'),'prescribed thermal return')
print('Both interpolation precisions, both prompt-window failures and control records checked.')
spins=read('logs/spin.txt')
high=read('logs/spin512.txt')
require(high.count('limbs=8 spin=')==5 and spins.count('tot Y ')==5 and high.replace('limbs=8 ','')==spins,'spin comparisons')
print('Five fixed-order black-hole spin comparisons agree at both precisions.')
print('PASS public release verification. This checks archived evidence without recomputing it.')
