"""Remote Lean verification. No lake calls, no edits to dependencies."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import os,subprocess,re
from pathlib import Path
def run(file):
    proc=subprocess.run(['/usr/bin/time','-f','peak_kib=%M',os.environ['LEAN'],'-j1','-DwarningAsError=true',file],
                        stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180)
    m=re.findall(r'peak_kib=(\d+)',proc.stdout)
    assert m and int(m[-1])<6000000
    return proc.returncode,proc.stdout
for stem,namespace in [('Propagation','GW'),('Certificates','GW.Cert')]:
    source=Path(stem+'.lean').read_text()
    assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide|extern|implemented_by)\b',source)
    names=re.findall(r'^theorem (\w+)',source,re.M)
    assert len(names)==len(set(names))==(36 if stem=='Propagation' else 239)
    audit='\n'.join(f'#print axioms {namespace}.{n}' for n in names)
    Path('Audit.lean').write_text(source+'\n'+audit+'\n')
    code,out=run('Audit.lean')
    print(out)
    assert code==0 and 'sorryAx' not in out
    for n in names:
        assert f"'{namespace}.{n}'" in out,n
    for ax in re.findall(r'depends on axioms: \[(.*?)\]',out,re.S):
        assert set(re.split(r',\s*',ax)) <= {'propext','Quot.sound','Classical.choice'}
    print('PASS',stem,len(names),'theorems, full axiom check')
source=Path('Propagation.lean').read_text()
for label,old,new in [
    ('inverse','√(F 0 / F z)','√(F z / F 0)'),
    ('slope','run b n 0 = 2*n*(b-1)','run b n 0 = n*(b-1)'),
    ('strict','↔ a/(2*n) < |b-1|','↔ a/(2*n) ≤ |b-1|'),
    ('UV','B^2 * L^k = 1) : L ≤ E','B^2 * L^k = 1) : E ≤ L'),
    ('IR','U^k = B^2) : E ≤ U','U^k = B^2) : U ≤ E'),
    ('helicity','exp t * exp (-t) = 1','exp t * exp t = 1'),
    ('graviton','(1.92:ℝ) < 2.23','(1.92:ℝ) > 2.23'),
    ('fractional','(0.15/10^14)^2 < 1','(0.15/10^14)^2 > 1'),
    ('photon','> 10^20 ∧\n    ((7.2','> 10^21 ∧\n    ((7.2')]:
    assert source.count(old)==1,label
    Path('Mutant.lean').write_text(source.replace(old,new))
    code,out=run('Mutant.lean')
    assert code==1 and 'error:' in out and 'unknown module' not in out and 'timeout' not in out, out
    print('REJECT',label,old,'=>',new,flush=True)
    print(out[:1100])
print('LEAN PASS')
