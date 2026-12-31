"""Verify calculation logs against the files on disk and summarize Monte Carlo errors."""
from pathlib import Path
import numpy as np
from scipy.stats import beta
import csv,re,hashlib,sys

# Use this only to compare an exact reproduction to a trusted, sealed release.
if '--check-seal' in sys.argv:
    expected = {name: h for h, name in (line.split('  ', 1) for line in
                Path('SHA256SUMS').read_text().splitlines())}
    for path in ('results/toys.csv', 'results/profiles.csv', 'results/likelihood.csv'):
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected[path]:
            raise ValueError(f'{path} differs from the sealed run')

def logged(name,paths):
    s=Path('logs',name+'.txt').read_text()
    for path in map(Path,paths):
        assert hashlib.sha256(path.read_bytes()).hexdigest()+'  '+path.name in s,(name,path)
    assert 'Scratch removed and absence verified.' in s
    return s
reference=None
for host in ('arm64','linux-a','linux-b'):
    s=logged(host,['src/check.cpp','data/angles.csv','data/efficiency.csv','data/torque.csv','results/stations.in',*Path('src').glob('*.hpp')])
    assert not re.search('FAIL|runtime error|ERROR: AddressSanitizer',s)
    assert s.count('\nPASS\n')==4
    for b in ('Release','San'):
        for p in (256,512):
            block=s.split('BEGIN %s %d'%(b,p))[1].split('END %s %d'%(b,p))[0]
            assert block.count('grad2 ')==14 and block.count('direct ')==12 and block.count('cut[nm]')==6
            assert 'bits '+str(p) in block and 'PASS' in block
            limits=re.findall(r'^(DP|ultra|cov) coeff .*?white\[nm\] \[([^ ]+).*? Xwhite \[([^ ]+).*? cut\[nm\] \[([^ ]+)',block,re.M)
            assert len(limits)==6
            if reference is None:reference=limits
            assert limits==reference
    assert '0cf16b4baaba063bd3c83b801e936fac2b8ee0d97224ed29479fe7bb6eb370ef  host.sh' in s
    print(host,'four builds/precisions verified')
with open('results/lower.csv','w') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('N class SK_white_nm X_white_nm tied_nm'.split())
    for i,rec in enumerate(reference):w.writerow([376+i//3,*rec])
s=logged('lean',['proof/Squeeze.lean'])
assert 'd74d8b690fb0d2eb8a0dde8c3f0e47129ea5d8a66c4993ad9eadbdcbb64b20b8  lean.sh' in s
assert s.count('REJECTED')==12 and s.count('Mutation ')==12
axs=re.findall(r'depends on axioms: \[(.*?)\]',s.split('Mutation')[0])
assert len(axs)==16 and all(set(x.split(', ')) <= {'propext','Classical.choice','Quot.sound'} for x in axs)
assert 'sorryAx' not in s.split('Mutation')[0] and 'version 4.37.1' in s
print('Lean 16 axiom checks and 12 mutations')
s=logged('arm64-toys',['src/toys.cpp','results/toys.in','data/torque.csv'])
assert 'hw.ncpu: 18' in s
r=np.genfromtxt('results/toys.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
# Check empirical numerators, denominators, grid identity and fit accounting
# before printing or interpolating any toy results.
expected_grid = {(k, mode): [20, 22, 24, 26, 28, *range(30, 43-2*i)]
                 for i,k in enumerate('GEY') for mode in ('all','normalized')}
expected_grid['G','gap'] = [37]
grid = {}
profile = {(z['kernel'], int(z['R_um'])): float(z['delta0'])
           for z in csv.DictReader(open('results/profiles.csv'))}
for z in r:
    k,mode,x = z['kernel'],z['aux'],z['R_um']
    if (k,mode) not in expected_grid or x not in expected_grid[k,mode]:
        raise ValueError(f'unknown toy grid point {k} {mode} {x}')
    grid.setdefault((k,mode),[]).append(x)
    n,h,j,t,calls = (z[key] for key in ('n_each','kNewton','kR','slow','calls'))
    if not (n == 64000 and calls == 4*n and 0 <= t < h < n and 0 < j < n
            and all(a == int(a) for a in (n,h,j,t,calls))):
        raise ValueError(f'invalid trial counts at {k} {mode} {x}')
    if not np.allclose([z['pNewton'],z['pR'],z['CLs']], [h/n,j/n,j/h],
                       rtol=1e-9, atol=0):
        raise ValueError(f'inconsistent tail probabilities at {k} {mode} {x}')
    if not np.isfinite(z['qobs']) or (mode != 'normalized' and
            abs(z['qobs'] - profile[k,x]) > 1e-6):
        raise ValueError(f'inconsistent observed score at {k} {mode} {x}')
if grid != expected_grid:
    raise ValueError('incomplete, duplicate, reordered or unknown toy grid')

# Check the entire normalized toy grid. likelihood.csv samples only part of it.
from likelihood import fit_lik
norm = {(z['kernel'],z['R_um']):z['qobs'] for z in r if z['aux']=='normalized'}
with open('results/toys.in') as stream:
    count = int(next(stream))
    for kernel in 'GEY':
        ref = None
        for index in range(count):
            key, width = next(stream).split()
            width = int(width)
            if key != kernel or (index == 0 and width != 0):
                raise ValueError('invalid toy response grid')
            next(stream)  # auxiliary optimum
            next(stream)  # observed Q
            c = np.loadtxt(stream,max_rows=285).reshape(285,6,3)
            if index == 0:
                ref = fit_lik(c,False)[0]
            elif (key,width) in norm:
                diff = fit_lik(c,False)[0] - ref - norm.pop((key,width))
                if not np.isfinite(diff) or abs(diff) > 1e-6:
                    raise ValueError(f'inconsistent normalized contrast at {key} {width}')
    if norm or stream.read().strip():
        raise ValueError('missing or surplus toy responses')
print('pseudo-experiments',2*sum(r['n_each']),'fits',sum(r['calls']),'slow exits',sum(r['slow']),'worst row',max(r['slow']))
# Clopper-Pearson 97.5% for each tail, yielding >=95% Bonferroni coverage
# for a pointwise ratio. Include a separate worst-case slow-exit stress test.
def ci(k,n):
    return beta.ppf(.0125,k,n+1-k),beta.ppf(.9875,k+1,n-k)
with open('results/calibration.csv','w') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('kernel aux R_um pR pR_lo pR_hi CLs CLs_lo CLs_hi worstSlowLo worstSlowHi'.split())
    for z in r:
        k,h,n,t=[int(z[field]) for field in ('kR','kNewton','n_each','slow')]
        a,b=ci(k,n);c,d=ci(h,n)
        low=max(0,k-t)/(h+t);high=(k+t)/(h-t)
        row=[z['kernel'],z['aux'],int(z['R_um']),k/n,a,b,k/h,a/d,b/c,low,high]
        w.writerow(row)
        if z['kernel']=='G' and z['R_um']==37: print('G37',*row[1:])
for name in 'GEY':
    for mode in ('all','normalized'):
        tab=r[(r['kernel']==name)&(r['aux']==mode)]
        for field in ('pR','CLs'):
            below=np.flatnonzero(tab[field]<.05)
            if not len(below) or not below[0]:
                raise ValueError(f'no bracket for {name} {mode} {field}')
            j=below[0]
            z=tab[j-1:j+1]
            print(name,mode,field,z['R_um'],z[field],'linear',np.interp(.05,z[field][::-1],z['R_um'][::-1]))
# Confirm the independently optimized normalized profile against the C++ implementation.
q=np.genfromtxt('results/likelihood.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
for z in q[q['covariance']=='diagonal']:
    match=r[(r['kernel']==z['kernel'])&(r['aux']=='normalized')&(r['R_um']==z['R_um'])]
    if len(match):assert abs(match[0]['qobs']-z['delta'])<1e-6
print('Normalized grid comparisons passed.')
