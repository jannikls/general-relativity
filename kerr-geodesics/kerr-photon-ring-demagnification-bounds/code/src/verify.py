"""Recompute exact decimal intersections from the six transcripts and audit the evidence."""
from pathlib import Path
from decimal import Decimal as D,getcontext
from hashlib import sha256
import sys, re
if not __debug__: raise RuntimeError("Enable assertions")
getcontext().prec=380
def pair(s):
    if s.startswith('['): c,r=map(D,s[1:-1].split(' +/- '))
    else:c,r=D(s),D(0)
    assert c.is_finite() and r>=0
    return c-r,c+r
def rows(s):
    x=dict(line.split('\t') for line in s.splitlines())
    assert len(x)==len(s.splitlines())==10201
    return {k:pair(v) for k,v in x.items()}
def check_polar_gaps(bounds):
    # Regression windows for the continuous lift and positive static delay excess.
    # Endpoint subtraction uses the same Decimal precision as the table.
    for left,right,lo,hi in (
        ('KerrDelta','staticDelta','1.056942365','1.056942375'),
        ('staticTau','KerrTau','0.093198535','0.093198545')):
        a,b=bounds['twin/'+left],bounds['twin/'+right]
        assert D(lo)<a[0]-b[1]<=a[1]-b[0]<D(hi), (left,right)

    # Resolve both values to the ten decimals in the paper as well.
    for left,right,center in (
        ('KerrDelta','staticDelta','1.0569423663'),
        ('staticTau','KerrTau','0.0931985415')):
        a,b=bounds['twin/'+left],bounds['twin/'+right]
        assert D(center)-D('5e-11')<a[0]-b[1]<=a[1]-b[0]<D(center)+D('5e-11')

def checkall():
    runs=[]
    for h in ('darwin','linux-a','linux-b'):
        log=Path('evidence',h+'.log').read_text()
        if h=='linux-a':
            assert int(re.search(r'memory.peak (\d+)',log)[1])<2147483648
            assert 'memory.max 2147483648' in log and 'memory.swap.max 0' in log
        for f in 'balls.hpp kerr.hpp static.hpp finite.hpp run.cpp seeds.tsv arb.sh'.split():
            path=Path('checks' if f=='arb.sh' else 'src',f)
            assert sha256(path.read_bytes()).hexdigest()+'  '+f in log,f
        for mut,diag in zip(('inner','annulus','twin','factor'),('IE D bracket','finite root','twin contraction','edge')):
            assert re.search(r'^REJECT '+diag+r'.*\nMUTATION FAILED AS EXPECTED '+mut+r'$',log,re.M)
        assert 'ARITHMETIC VERIFIED' in log and log.count('PASS 10201')==2
        for b in ('256','512'):
            s=log.split('BEGIN '+b+'\n')[1].split('END '+b+'\n')[0]
            assert sha256(s.encode()).hexdigest()+'  '+b+'.tsv' in log
            runs.append(rows(s))
    for f in sys.argv[1:]:runs.append(rows(Path(f).read_text()))
    assert all(r.keys()==runs[0].keys() for r in runs)
    s='quantity\tlower\tupper\n'
    bounds={}
    for k in sorted(runs[0]):
        l=max(r[k][0] for r in runs[:6]);u=min(r[k][1] for r in runs[:6])
        assert l<=u,(k,l,u)
        for run in runs[6:]:assert max(l,run[k][0])<=min(u,run[k][1]),k
        bounds[k]=(l,u)
        s+=f'{k}\t{l}\t{u}\n'
    check_polar_gaps(bounds)
    assert Path('data/bounds.tsv').read_text()==s
    print(len(bounds),'overlapping enclosures in',len(runs),'runs, 12 numerical rejections')
    assert all(D(lo)<bounds['target/delta'][0]<bounds['target/delta'][1]<D(hi) for lo,hi in [('-0.18','0.16'),('-0.17','0.01'),('-0.14','0.05')])
    for key in ['twin/KerrDelta','twin/KerrTau']:
        mutant=tuple((v+D('3.141592653589793'))/2 if key.endswith('Delta') else v*D('0.995') for v in bounds[key])
        try: check_polar_gaps({**bounds,key:mutant})
        except AssertionError: print('REJECTED by gap test',key)
        else: raise RuntimeError(key)
    print('PASS')
if __name__=='__main__':checkall()
