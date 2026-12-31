"""Replay exact algebra and compare with archived output. No network or local Lean."""
import sys, subprocess, hashlib, re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parents[1]
def compare(name):
    result=subprocess.check_output([sys.executable,'-B',str(root/'src'/(name+'.py'))],cwd=root)
    assert result==(root/'logs'/(name+'.txt')).read_bytes(),name
    print(name,'reproduced',hashlib.sha256(result).hexdigest(),flush=True)
def digest(f):return hashlib.sha256((root/f).read_bytes()).hexdigest()
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Replay requires Python assertions. Remove -O or PYTHONOPTIMIZE.')
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(compare,['collision','geometry','cartan','spin','classA','waves','extra']))
    coeffs=subprocess.check_output([sys.executable,'-B',str(root/'src/classA.py'),'--coefficients'],cwd=root)
    assert b''.join(l for l in coeffs.splitlines(keepends=True) if l.startswith(b'const char'))==(root/'src/coeffs.h').read_bytes()
    print('determinant input restored from exact projection')
    lean=(root/'logs/lean.txt').read_text()
    assert digest('lean/Weyl.lean') in lean and 'version 4.37.1,' in lean
    assert '50 distinct axiom queries passed' in lean and 'sorryAx' not in lean
    names=re.findall(r'^theorem (\w+)',(root/'lean/Weyl.lean').read_text(),re.M)
    assert len(set(names))==len(names)==50
    assert names==re.findall(r"^'ExactCopy\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",lean,re.M)
    assert len(set(re.findall(r'^Mutant \d+ (\w+) ',lean,re.M)))==lean.count('REJECTED')==10
    assert 'scratch removed and checked' in lean
    print('Lean input digest, 50 named axiom lists and ten negative tests verified')
    reference=None
    for host in ['arm64','x86-a','x86-b']:
        log=(root/'logs'/(host+'.txt')).read_text()
        assert digest('src/balls.cpp') in log and digest('src/coeffs.h') in log
        assert 'scratch removed and checked' in log
        if host!='arm64': assert 'address space cap KiB 1200000' in log
        block=log[log.index('precision 256'):log.index('PASS')]
        assert 'precision 512' in block and block.count('zero enclosures 6772 exclusions 9942')==2
        if reference is None: reference=block
        assert block==reference
        print(host,'Arb file digests and precision reports match')
