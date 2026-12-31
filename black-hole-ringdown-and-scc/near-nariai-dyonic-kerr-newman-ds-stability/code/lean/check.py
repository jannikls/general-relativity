"""Local Lean replay. Use the submitted mutation list and retain actual diagnostics."""
import ast, re, hashlib, subprocess, sys
from pathlib import Path
src=Path('Stability.lean').read_text()
names=re.findall(r'^(theorem|def) (\w+)',src,re.M)
changes=ast.literal_eval(next(n.value for n in ast.parse(Path('changes.py').read_text()).body if isinstance(n,ast.Assign) and n.targets[0].id=='CHANGES'))
assert len(names)==43 and len(changes)==40 and [n for k,n in names if k=='theorem']==[x[0] for x in changes]
assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|partial|implemented_by)\b',src)
def lean(f,failed=False):
    p=subprocess.run(['lean','-j1',f],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240)
    print(f,hashlib.sha256(Path(f).read_bytes()).hexdigest(),'rc',p.returncode,flush=True)
    print(p.stdout,flush=True)
    assert p.returncode==int(failed)
    return p.stdout
ax=lean('Check.lean')
a=re.findall(r"^'Stability\.(\w+)' (?:depends on axioms: \[([^\]]+)\]|does not depend on any axioms)$",ax,re.M)
assert [n for n,_ in a]==[n for _,n in names] and all(not deps or set(deps.split(', '))<={'Classical.choice','Quot.sound','propext'} for _,deps in a)
header='module\nimport Stability\nopen Stability Filter Topology\nset_option maxHeartbeats 1500000\n'
def make(n,x,y,mut=False):
    start=src.index('theorem '+n+' ')
    t=src[start:src.index('\n\n',start)]
    assert t.split(':= by')[0].count(x)==1 and x!=y
    return 'namespace Audit_'+n+'\n'+(t.replace(x,y,1) if mut else t)+'\nend Audit_'+n+'\n'
Path('Control.lean').write_text(header+''.join(make(*c) for c in changes))
assert not lean('Control.lean').strip()
# Prove that each modified declaration has a well-formed type independently
# of the proof. A typed lambda is the identity on the mutated proposition.
def pure_type(c):
    n=c[0]
    decl=make(*c,True).split(':= by')[0].strip()
    # Find the top-level colon after all explicit and implicit arguments.
    depth=0
    body=decl.index('theorem ')
    for i in range(body,len(decl)):
        if decl[i] in '([{': depth+=1
        if decl[i] in ')]}': depth-=1
        if decl[i]==':' and not depth: break
    assert decl[i]==':' and depth==0
    return decl[:i]+': ('+decl[i+1:]+') → ('+decl[i+1:]+') := fun h => h\nend Audit_'+n+'\n'
Path('MutantTypes.lean').write_text(header+''.join(pure_type(c) for c in changes))
types=lean('MutantTypes.lean')
assert 'error:' not in types
print('ALL-MUTANT-TYPES-OK',flush=True)
for c in changes:
    data=header+make(*c,True)
    Path('Trial.lean').write_text(data)
    print('MUTATE',*c,flush=True)
    msg=lean('Trial.lean',True)
    errs=re.findall(r'^Trial.lean:(\d+):\d+: error',msg,re.M)
    assert errs and all(data[:data.index(':= by')].count('\n')+1<=int(e)<data.count('\n') for e in errs)
    assert not re.search('unknown identifier|unexpected token|unknown module|timeout|exception|failed to synthesize|ambiguous|parser|expected token|heartbeat|stack overflow',msg,re.I)
    print('REJECT',c[0],*errs,flush=True)
print('SUCCESS 40 3 40')
