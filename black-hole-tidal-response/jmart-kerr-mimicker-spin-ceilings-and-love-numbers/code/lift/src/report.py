"""Verify the transcript inventory. The ball assertions themselves are in check.py."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re
from collections import Counter
import flint,sympy,sys
D=Path(__file__).resolve().parents[1]/'log'
def read(name):return (D/(name+'.log')).read_text()
print("Summary from",sys.version.split()[0],"python-flint",flint.__version__,"sympy",sympy.__version__)
for host in ('arm','alpha','beta','exact'):
    log=read(host)
    assert 'Traceback' not in log and log.splitlines()[-1].startswith('COMPLETE')
    cases=log.split('\nCASE ')[1:]
    print(host,log.splitlines()[-1])
    totals=Counter()
    for b in ([0] if host=='exact' else [256,384,512]):
        sub=[r for r in cases if r.startswith(str(b)+' ')]
        if b:
            assert log.count('SOLVE ')==15 and log.count('SPIN 2..2000 PASS')==3
        rel=[];bad=[];absmax=[];kk=[];bg=[];seen=set()
        for row in sub:
            fields=row.splitlines()[0].split()
            seen.add(tuple(fields))
            assert fields[-1]=='[-1]'
            assert row.count('PASS 52')==row.count('KK52')==1
            labels=re.findall(r'^(\S+) base .* linear ',row,re.M)
            assert len(set(labels))==len(labels)==52
            assert Counter(re.sub('[0-9]','',k) for k in labels)=={'E':21,'B':15,'Phi':1,'dH':15}
            mut='mutated True' in row
            totals[b,mut]+=1
            if mut:
                assert 'PASS 52 excluded 24' in row
            else:
                assert 'excluded 0 curl_checks 9' in row
            def stat(name):
                return float(re.search(name+r' \[([0-9.e+-]+)',row)[1])
            if not b:
                assert row.count(" base {} linear {}")==52 and "KK52 exact PASS" in row
            if b and mut:bad.append(stat('ratio_lower'))
            if b and not mut:
                rel.append(stat('ratio_upper'));kk.append(stat('max_linear'))
                absmax.append(stat('lin'));bg.append(stat('bg'))
        assert len(seen)==len(sub) and totals[b,False]==(8 if b else 4) and totals[b,True]==(4 if b else 0)
        if b:
            assert max(rel)<(9e-141 if b==512 else 1e-87 if b>256 else 1e-40)
            print(b,'clean',len(rel),'bad',len(bad),'rounded max bg / lin / rel / KK, min bad rel',max(bg),max(absmax),max(rel),max(kk),min(bad))
        else:print('radical cases',len(sub),'all 52+52 exact zero')
for f in ['ids1','ids2']:
    assert 'COMPLETE' in read(f) and read(f).count('gravity')==4 and read(f).count('sigma')==28
assert read('audit').count('REJECTED')==41 and read('Mutants').count('⊢ False')==41
assert 'PASS mutation coverage' in read('audit')
assert 'PASS' in read('phase') and 'PASS' in read('readout')
assert read('love').count('ambiguities ZERO')==5 and 'COMPLETE' in read('ancillary')
assert 'FAILED' not in read('reference') and 'Compared all seed' in read('reference')
print('lean axiom reports',sum(read(f).count('depends on axioms') for f in ('Spin','Numbers')))
print('PASS')
