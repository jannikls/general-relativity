from pathlib import Path
import re, json, hashlib, sys
sys.path.insert(0,str(Path(__file__).parent/'lean'))
from extra import sources
def sha(b):return hashlib.sha256(b).hexdigest()
def digest(p):return sha(p.read_bytes())
def rows(p):return [r.split() for r in p.read_text().splitlines()]
def formal(d,channels):
    src=Path('lean/Gyro.lean').read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|native_decide|axiom|unsafe|partial)\b',src)
    obj=json.loads((d/'lean.json').read_text())
    assert 'version 4.37.1,' in obj['version'] and obj['source']=={'Gyro':sha(src.encode())}
    decls=re.findall(r'^theorem (\w+)(.*)',src,re.M)
    assert len(decls)==48 and set(dict(decls))==set(obj['accepted'])==set(obj['rejected'])
    assert sum('ℕ' in rest for k,rest in decls)==19
    assert sum('(' in rest.split(' : tau')[0] for k,rest in decls if k!='komar' and not k.startswith('value'))==32
    assert dict(re.findall(r'^theorem value(\w+) : tau .*? = (\S+) := by',src,re.M))==channels
    assert all(set(v)<={'propext','Quot.sound','Classical.choice'} for v in obj['accepted'].values())
    assert digest(d/'diagnostics.log')==obj['diagnostics']
    lines=['import Gyro','namespace Gyro','noncomputable section','set_option maxHeartbeats 3000000']
    orig={}
    for rule,block,k in re.findall(r'^-- MUT (.+?)\n(theorem (\w+) .*?)(?=\n\n|\Z)',src,re.M|re.S):
        left,right=rule.split(' => ')
        stmt,body=block.split(' := by',1)
        assert left in stmt+' := by' and left!=right
        altered=block.replace(left,right,1).replace('theorem '+k,'theorem mutant_'+k,1)
        assert altered.endswith(body)
        for ln in altered.splitlines():
            lines.append(ln);orig[len(lines)]=k
    assert sha(('\n'.join(lines+['end','end Gyro'])+'\n').encode())==obj['mutated']
    bad={}
    for label in (d/'diagnostics.log').read_text().splitlines():
        if 'error:' not in label:continue
        parsed=re.fullmatch(r'Mutants.lean:(\d+):\d+: error: (.*)',label)
        assert parsed and re.match(r'linarith failed|unsolved goals|ring failed|omega could not prove|not a positivity goal',parsed[2])
        bad.setdefault(orig[int(parsed[1])],[]).append(parsed[2])
    assert bad==obj['rejected'] and set(orig.values())==set(bad)
    w,x,owner=sources(src)
    errors=(d/'extra.log').read_text()
    imports='import Gyro\n'+''.join(f'#print axioms Gyro.{k}\n' for k in obj['accepted'])
    hashes={'Witness.lean':sha(w.encode()),'Extra.lean':sha(x.encode()),'Mutants.lean':obj['mutated'],'Imports.lean':sha(imports.encode())}
    hashes.update({p.name:digest(p) for p in Path('lean').iterdir() if p.is_file()})
    hashes.update({k:digest(d/k) for k in ('diagnostics.log','extra.log','lean.json')})
    assert hashes=={n:h for h,n in rows(d/'formal.sha256')}
    assert "'Gyro.alsoSolvable' depends on axioms: [propext, Classical.choice, Quot.sound]" in errors
    fail=set()
    for line in errors.splitlines():
        if 'error:' not in line:continue
        match=re.fullmatch(r'Extra.lean:(\d+):\d+: error: (.*)',line)
        assert match and re.match(r'unsolved goals|omega could not prove|linarith failed|ring failed|Tactic .rewrite. failed',match[2])
        if not match[2].startswith('Tactic'):fail.add(owner[int(match[1])])
    assert len(fail)==8 and fail==set(owner.values())
    print('Lean 4.37.1, 48 accepted, 48+8 proof rejections, inverseMode modified witness accepted')
