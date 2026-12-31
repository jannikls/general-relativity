"""Check the supplement from its top directory. Run without Python optimization."""
from pathlib import Path
from hashlib import sha256
import sys, subprocess, re
assert __debug__
root=Path(__file__).resolve().parent
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
manifest=root/'SHA256SUMS'
assert manifest.is_file()
pins={s[66:]:s[:64] for s in manifest.read_text().splitlines()}
assert len(pins)==len(manifest.read_text().splitlines())
assert {str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p!=manifest}==set(pins)
for name,h in pins.items():assert digest(root/name)==h,name
print('PASS',len(pins),'checksums',flush=True)
proofs=(root/'proofs/compiler.txt').read_text()
assert 'version 4.37.1,' in proofs
for file,ns,n,k in [('Focus','Focus',19,5),('Kerr','Audit',14,12)]:
    path=root/'proofs'/(file+'.lean')
    assert digest(path)+' '+path.name in proofs
    source=path.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|opaque|extern)\b',source)
    names=re.findall(r'^theorem (\w+)',source,re.M)
    assert len(set(names))==len(names)==n
    for name in names:
        assert proofs.count(f"'{ns}.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]")==1
    assert proofs.count('REJECT '+file+' ')==k
    print('PASS compiler records',file,n,k,flush=True)
for path,target in [
 ('geometry/verify.py','validation/geometry.log'),
 ('polar/verify.py','validation/polar.log'),
 ('geometry/src/algebra.py','checks/algebra.log'),
 ('geometry/src/gauge.py','checks/gauge.log'),
 ('polar/src/symbolic.py','checks/symbolic.log'),
 ('checks/metric.py','checks/metric.log'),
 ('checks/operator_identity.py','checks/operator.log'),
 ('checks/second_grid.py','checks/grid.log'),
 ('transform/integrate.py','transform/transform.log'),
 ('checks/negative.py','validation/negative.log')]:
    p=root/path
    got=subprocess.check_output([sys.executable,'-B',p.name],cwd=p.parent,text=True)
    assert got.strip()==(root/target).read_text().strip(),path
    print('PASS',path,flush=True)
print('All saved calculations agree. For live proof compilation use proofs/run.py.')

