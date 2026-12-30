"""Fresh compilation and live rejection, only on the designated Lean host."""
from pathlib import Path
import json,re,hashlib,subprocess as sp,sys
assert __debug__
def lean(*args,bad=False):
    r=sp.run(['lean','-j2',*args],text=True,stdout=sp.PIPE,stderr=sp.STDOUT)
    if r.returncode!=int(bad):raise ValueError((args,r.returncode,r.stdout[:5000]))
    return r.stdout
def digest(b):return hashlib.sha256(b.encode()).hexdigest()
version=lean('--version').strip()
assert 'version 4.37.1,' in version
theorems={}
hashes={}
for mod in ['Gyro']:
    code=Path(mod+'.lean').read_text()
    hashes[mod]=digest(code)
    assert not re.search(r'\b(sorry|sorryAx|admit|native_decide|axiom|unsafe|partial)\b',code)
    Path(mod+'.olean').unlink(missing_ok=True)
    print('compiling',mod,file=sys.stderr,flush=True)
    msg=lean('-o',mod+'.olean',mod+'.lean')
    assert not msg,msg[:5000]
    for m in re.finditer(r'^-- (MUT[^\n]+)\n(theorem (\w+) .*?)(?=\n\n|\Z)',code,re.M|re.S):
        spec,body,k=m.groups()
        assert k not in theorems
        if spec.startswith('MUTATION'):
            body=body.replace(' : ℚ) =',' : ℚ) + 1 =',1)
        else:
            a,b=spec[4:].split(' => ')
            assert a in body,(k,a)
            body=body.replace(a,b,1)
        assert body!=m[2]
        theorems[k]=body.replace('theorem '+k,'theorem mutant_'+k,1)
    assert set(re.findall(r'^theorem (\w+)',code,re.M))<=set(theorems)
Path('Imports.lean').write_text('import Gyro\n'+''.join(f'#print axioms Gyro.{k}\n' for k in theorems))
actual={}
for line in lean('Imports.lean').splitlines():
    p=re.fullmatch(r"'Gyro\.(\w+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)",line)
    assert p,line
    actual[p[1]]=p[2].split(', ') if p[2] else []
    assert set(actual[p[1]])<={'propext','Quot.sound','Classical.choice'}
assert set(actual)==set(theorems)
lines=['import Gyro','namespace Gyro','noncomputable section','set_option maxHeartbeats 3000000']
which={}
for k,body in theorems.items():
    for line in body.splitlines():
        lines.append(line);which[len(lines)]=k
lines.extend(['end','end Gyro'])
neg='\n'.join(lines)+'\n'
Path('Mutants.lean').write_text(neg)
print('testing',len(theorems),'mutants',file=sys.stderr,flush=True)
err=lean('-DmaxErrors=2000','Mutants.lean',bad=True)
Path('diagnostics.log').write_text(err)
failed={}
for n,label in re.findall(r'^Mutants.lean:(\d+):\d+: error: (.*)',err,re.M):
    assert not re.search('unknown|unexpected|invalid|import|synthesize|ambiguous|timeout|heartbeat|parser|recursion depth|not a function|mismatch',label,re.I),(which[int(n)],label)
    failed.setdefault(which[int(n)],[]).append(label)
assert set(failed)==set(theorems),set(theorems)-set(failed)
print(json.dumps(dict(version=version,accepted=actual,rejected=failed,source=hashes,mutated=digest(neg),diagnostics=digest(err)),indent=1))
