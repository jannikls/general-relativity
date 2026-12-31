"""Run in a fresh copy with the pinned Lake dependencies already built."""
from pathlib import Path
import os,json,re,subprocess,hashlib,sys
os.chdir(Path(__file__).parent)
assert __debug__
modules=json.loads(Path('lakefile.toml').read_text().split('roots = ')[1])
batches=json.loads(Path('batches.json').read_text())
dest=Path('.lake/build/lib/lean')
dest.mkdir(parents=True,exist_ok=True)
def run(*args,code=0):
    p=subprocess.run(['lake','env',*args],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    print(p.stdout,end='',flush=True)
    assert p.returncode==code,args
    return p.stdout
def digest(p):
    print(hashlib.sha256(p.read_bytes()).hexdigest(),p,flush=True)
assert 'version 4.37.1,' in run('lean','--version')
for pkg in json.loads(Path('lake-manifest.json').read_text())['packages']:
    rev=subprocess.check_output(['git','-C','.lake/packages/'+pkg['name'],'rev-parse','HEAD'],text=True).strip()
    assert rev==pkg['rev']
    print(pkg['name'],rev)
theorems=set()
for m in modules:
    f=Path(m+'.lean')
    digest(f)
    src=f.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|native_decide|axiom|unsafe|implemented_by|extern)\b',src)
    ns=re.search('^namespace (\\w+)',src,re.M)[1]
    names=re.findall(r'^theorem (\w+)',src,re.M)
    theorems.update((ns,n) for n in names)
    if ns=='Focusing':names+=re.findall(r'^def (\w+)',src,re.M)
    assert not run('lean','-j2','-DwarningAsError=true','-o',str(dest/(m+'.olean')),str(f)).strip()
    assert 'replaying '+m in run('leanchecker','-v',m).splitlines()
    q=Path('Dependencies.lean')
    with q.open('x') as out:
        print('import '+m,file=out)
        for n in names:print('#print axioms '+ns+'.'+n,file=out)
    try: result=run('lean',q.name)
    finally:q.unlink()
    rows=re.findall(r"^'"+ns+r"\.(\w+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)$",result,re.M)
    assert [r[0] for r in rows]==names
    assert all(not a or set(a.split(', '))<={'Classical.choice','propext','Quot.sound'} for _,a in rows)
rejected=[]
for f,rows in batches.items():
    path=Path('tests')/f
    digest(path)
    text=run('lean','-j2',str(path),code=int(bool(rows)))
    if not rows:
        assert not text.strip()
        continue
    assert not re.search(r'maximum recursion|timeout|heartbeats|panic|unknown identifier|unknown constant|unexpected token|out of memory|stack overflow|invalid field|internal exception|failed to synthesize|unknown tactic',text,re.I)
    errors=[int(n) for n in re.findall(r'^(?:tests/)?'+re.escape(f)+r':(\d+):\d+: error',text,re.M)]
    assert errors and all(any(a<=i<=b for n,a,b in rows) for i in errors)
    ns=re.search('^namespace (\\w+)',path.read_text(),re.M)[1]
    for n,a,b in rows:
        i=next(i for i in errors if a<=i<=b)
        print('REJECT',f,i,ns+'.'+n)
        rejected.append((ns,n))
assert len(theorems)==138 and set(rejected)==theorems and len(rejected)==148
print('PASS 138 proofs, 148 rejections')
