"""Run both proof files and reject changes in the corresponding declaration."""
from pathlib import Path
import hashlib, re, subprocess as sp
assert __debug__
def sha(s): return hashlib.sha256(s.encode()).hexdigest()
version=sp.check_output(['lean','--version'],text=True).strip()
assert 'version 4.37.1,' in version
print(version)
tests=[
('witness','341/32','342/32'),
('unbounded','-10*k','-11*k'),
('noScalar','16/64','24/64'),
('stripError','2*k*','3*k*'),
('stripSubtract','2*f -','3*f -'),
('kinetic','m ≤ x','m < x'),
('eventuallyNegative','a < 0','a ≤ 0'),
('weightBound','19/2000','18/2000'),
('seam','2*(a-b)','3*(a-b)'),
('diagonalCap','D ≤ θ','D < θ'),
('physical','r*G/(2*N*R)','r*G/(N*R)'),
('oneWindow','r*G/(2*N*R)','r*G/(N*R)'),
('budgets','2.17675','2.17676'),
('signedWindow','0.238','0.239'),
('path','d k ≤ θ','d k < θ'),
('quadrature','u ≤ m+r/4000','u ≤ m+r/4001')]
for file in ['Strip','Cutoff']:
    src=Path(file+'.lean').read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|partial|native_decide|implemented_by)\b',src)
    names=re.findall(r'^theorem (\w+)',src,re.M)
    mut=tests if file=='Strip' else [tuple(x[10:].split('|')) for x in src.splitlines() if x.startswith('-- change ')]
    assert names==[m[0] for m in mut] and len(names)==(16 if file=='Strip' else 17)
    def run(s):
        p=sp.run(['lean','-j2','--stdin'],input=s,text=True,capture_output=True)
        return p.returncode,p.stdout+p.stderr
    deps=(['Q'] if file=='Strip' else [])+names
    c,o=run(src+'\n'+''.join('#print axioms Bridge.'+name+'\n' for name in deps))
    assert c==0 and len(o.splitlines())==len(deps),o
    for t,l in zip(deps,o.splitlines()):
        m=re.fullmatch("'Bridge."+t+r"' depends on axioms: \[(.*)\]",l)
        assert (m and set(m[1].split(', '))<={'Classical.choice','Quot.sound','propext'}) or l=="'Bridge."+t+"' does not depend on any axioms",l
    print('PASS',file,sha(src),len(names),'theorems')
    print(o,end='')
    for t,x,y in mut:
        i=src.index('theorem '+t+' ')
        j=src.index(':=',i)
        assert src[i:j].count(x)==1
        s=src[:i]+src[i:j].replace(x,y)+src[j:]
        lo=src[:i].count('\n')+1
        hi=src[:src.index('\n\n',j)].count('\n')+1
        c,o=run(s)
        errors=re.findall(r'^<stdin>:(\d+):\d+: error',o,re.M)
        assert c==1 and errors and lo<=int(errors[0])<=hi,(t,lo,hi,o)
        print('REJECT',t,sha(s),'error line',errors[0])
print('All 33 statement mutations rejected')
