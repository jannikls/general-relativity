"""Verify the intact distribution before fetching data or regenerating results."""
from pathlib import Path
import csv, hashlib, json, math, re
if not __debug__: raise SystemExit('Run without -O')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_text())
def receipt(n):return Path('receipts/'+n+'.txt').read_text()
files={p.as_posix() for p in Path('.').rglob('*') if p.is_file()}
listed={}
for line in Path('SHA256SUMS').read_text().splitlines():
    d,p=line.split('  ',1)
    assert p not in listed and d==sha(p),p
    listed[p]=d
assert files==set(listed)|{'SHA256SUMS'}
assert not any(p.is_symlink() for p in Path('.').rglob('*'))
assert not any(p.lower().endswith(('.pdf','.zip','.npz','.olean')) for p in files)
pins=load('data/sources.json')
assert len(pins)==23 and load('src/sources.json')=={k:v['url'] for k,v in pins.items()}
live={name:(int(n),d) for name,n,d in (s.split() for s in receipt('downloads').splitlines())}
assert len(live)==7
for product in load('data/products.json'):
    for f in product['files']:
        p=pins[f['name']]
        assert live[f['name']]==(f['bytes'],f['sha256'])==(p['size'],p['sha256'])
        assert p['url']==f['url']
cert=load('results/arb_reference.json')
assert len(cert)==211 and cert['bits']==192 and len(cert['inputs'])==5
assert all(pins[k]['sha256']==v for k,v in cert['inputs'].items())
assert sha('results/arb_reference.json')==load('results/checks.json')['arb_sha256']
assert sha('results/arb_reference.json') in receipt('regeneration')
src=Path('proofs/Bounds.lean').read_text()
names=re.findall(r'^theorem (\w+)',src,re.M)
assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide|sorryAx)\b',src)
lean=receipt('lean')
assert sha('proofs/Bounds.lean') in lean and 'version 4.37.1' in lean
assert len(names)==10 and lean.count('REJECTED ')==18
for name in names:
    assert f"'Bounds.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]" in lean
    assert 'REJECTED independent '+name in lean
    assert re.search(r'^challenge_'+name+r'\.lean:\d+:\d+: error:',lean,re.M)
for i in range(8):
    assert f'REJECTED mutant{i}.lean' in lean
    assert re.search(r'^mutant'+str(i)+r'\.lean:\d+:\d+: error:',lean,re.M)
builds=receipt('builds')
assert builds.count(sha('src/interval.cpp'))==2 and builds.count(sha('receipts/interval.txt'))==4
assert builds.count('REJECT frequency')==2 and builds.count('sanitizer output byte identical')==2
s=receipt('interval')
assert len(re.findall('^floor ratio ',s,re.M))==30
assert len(re.findall('^rank ',s,re.M))==9 and s.endswith('PASS interval checks\n')
bands=[[float(y) for y in re.findall(r'cdf \[([^ ]+) ',x)] for x in s.splitlines() if x.startswith('bin ')]
assert len(bands)==14 and [sum(.025<v<.975 for v in column) for column in zip(*bands)]==[14,13,14]
assert bands[7][1]<.025
z=load('results/summary.json')
rows=list(csv.DictReader(open('results/evidence.csv')))
assert len(z)==18 and len(rows)==166
for r in rows:
    m,k=r['model'],r['variant']
    value=float(r['lnZ'])
    assert value==z[m][k]['logZ']
    for b in ('bh','pl'):
        x=z[b].get(k,z[b]['hd14'])['logZ']
        assert math.isclose(value-x,float(r['delta_'+b]),abs_tol=1.e-12)
assert len(list(csv.DictReader(open('results/rank.csv'))))==108
assert len(receipt('literature').splitlines())==37
ledger=list(csv.DictReader(open('receipts/numbers.tsv'),delimiter='\t'))
assert len(ledger)==2190 and all(int(r['index'])==i and r['basis'] for i,r in enumerate(ledger,1))
assert sum(r['class']=='generated table' for r in ledger)==474
print('PASS',len(listed),'files, 23 pins, 10 theorems, 18 rejected mutations, 4 builds, 211 fields, 166 evidence rows, 2190 tokens')

