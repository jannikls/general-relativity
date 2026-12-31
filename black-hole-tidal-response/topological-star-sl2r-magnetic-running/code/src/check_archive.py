"""Remote consistency check for the packaged reports, witness chain, and logs."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from pathlib import Path
import re, csv, hashlib
root=Path(__file__).resolve().parents[1]
def read(name): return (root/name).read_text()
assert not any(p.name.startswith(".") or p.is_symlink() for p in root.rglob("*"))
assert len(list(root.glob("*.md")))==4
links=0
for f in root.glob('*.md'):
    for target in re.findall(r'\]\(([^)]+)\)',f.read_text()):
        if target.startswith('https://'): continue
        assert (root/target).is_file(),(f,target)
        links+=1
print('Internal references',links,'OK')
for prefix,source,log,count in [('Star','Certificate','lean',73),('Resonance','Supergravity','rows',142)]:
    path='src/'+source+'.lean'
    src=read(path)
    rep=read('evidence/'+log+'.log')
    assert not re.search(r'\b(axiom|admit|sorry|native_decide|unsafe|sorryAx)\b',src)
    names=re.findall(r'^theorem (\w+) ',src,re.M)
    assert len(set(names))==len(names)==count
    lines=[x for x in rep.splitlines() if x.startswith("'")]
    assert lines==["'%s.%s' depends on axioms: [propext, Classical.choice, Quot.sound]"%(prefix,n) for n in names]
    print(path,count,'accepted with standard axioms')
# Reconstruct the chain of identifiers in each proof statement.
witnesses={}
for name,body in re.findall(r'^def (c\d\d_\d+) .*? := ⟨(.*?)⟩',src,re.M):
    assert name not in witnesses
    witnesses[name]=body
rows={}
for name,body in re.findall(r'^theorem (row_\w+) .*?\n    (band .*?) := by',src,re.M):
    rows[name]=body
for l in range(1,6):
    for j in range(4):
        def label(k):
            name=f'c{l}{j}_{k}'
            return '('+name+' b s)' if name in witnesses else 'zero'
        assert witnesses[f'c{l}{j}_0']==', '.join(str(int(i==j)) for i in range(4))
        assert label(2*l+1)=='zero'
        for k in range(1,2*l+2):
            assert rows.pop(f'row_{l}_{j}_{k:02}')==f'band b s 1 {l} ({l+1-k}) {label(k-1)} {label(k-2)} {label(k)}'
assert not rows
print('140 band statements form 20 contiguous unit-source chains through resonance')
q=list(csv.reader(read('evidence/quotients.tsv').splitlines(),delimiter='\t'))[1:]
assert [(int(l),int(i),int(j)) for l,i,j,v in q]==[(l,i,j) for l in range(1,6) for i in range(4) for j in range(4)]
assert sum(v!='0' for l,i,j,v in q)==64
for h in ['darwin','limited','linux','darwin-sanitized','linux-sanitized']:
    out=read('evidence/'+h+'.log')
    assert re.findall('^PASS tests=4246 magnetic=1200 quadratures=12 precision=(.*)$',out,re.M)==['256','512']
    assert out.count('quadratic unprojected radial solves=175')==2
assert len(set(re.findall(r'^REJECT (\w+)',read('evidence/mutation.log'),re.M)))==30
assert read('evidence/breakdata.log').count('REJECT ')==7
print('80 matrix positions, ten precision runs, 37 mutation rejections OK')
files={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p != root/'SHA256SUMS'}
manifest={}
for line in read('SHA256SUMS').splitlines():
    digest,name=line.split('  ',1)
    assert name not in manifest and name in files
    manifest[name]=digest
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest
assert files==set(manifest)
assert len(files)==52
print('SHA256SUMS matches all',len(files),'payload files')
