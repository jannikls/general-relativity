if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from pathlib import Path
import re, subprocess, sys
root=Path(__file__).resolve().parent
proof=root/('proofs' if len(sys.argv)==1 else '.')
register=set()
for k,gen,count,nt in [('flux','mutate',152,53),('tower','challenge',167,64)]:
    path=root/k/'lean'
    logdir=proof/k/'lean'
    text=(logdir/'axioms.log').read_text()
    rows=re.findall(r"'([\w.]+)' depends on axioms: \[([^\]]+)\]",text)
    expected=re.findall(r'^#print axioms (\S+)',(path/'Axioms.lean').read_text(),re.M)
    assert len(set(expected))==len(expected)==count==len(rows)
    assert set(expected)==set(n for n,v in rows)
    for n,v in rows:
        assert set(v.replace('\n',' ').replace(' ','').split(','))=={'propext','Classical.choice','Quot.sound'},n
    register.update(expected)
    assert all(not re.search(r'\b(sorry|admit|sorryAx|axiom|native_decide)\b',f.read_text()) for f in path.glob('*.lean'))
    assert 'POSITIVE_EXIT=0' in (logdir/'rebuild.log').read_text()
    assert len((path/('ranges.tsv' if k=='tower' else 'mutation-map.tsv')).read_text().splitlines())==nt
    # Replay the source and transcript comparisons on copies.
    import shutil,tempfile
    with tempfile.TemporaryDirectory(dir=root) as work:
        for f in [*path.glob('*.lean'),*path.glob('*.tsv'),*logdir.glob('*.log')]:
            shutil.copyfile(f,Path(work)/f.name)
        subprocess.run([sys.executable,root/k/'src'/(gen+'.py'),'check'],cwd=work,check=True)
    print(k,count,'standard triple only',nt,'controls and expected rejections',flush=True)
names=re.findall(r'`([\w.]+)',(root/'Joint.lean').read_text())
assert len(names)==len(register)==319 and set(names)==register
assert (proof/'joint.log').read_text().strip().splitlines()==['Same type KNRem.sq_shift and EnvBarrier.sq_up','Imported 319 theorem names']
print('319 declarations, 318 distinct elaborated types, 117 paired rejections')
