"""Reconcile 3 hosts, consistency checks on archived logs and independent fit controls."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
from pathlib import Path
import math, json, statistics, re, hashlib, csv
from itertools import product,combinations
import numpy as np
from flint import arb,ctx
ctx.prec=256
ctx.threads=1
p=Path('certificates')
a=Path('data/archive')
def read(name):return json.loads((p/name).read_text())
hosts=['alpha','beta','gamma']
facts=[read(f'exact-{h}.json') for h in hosts]
hashes=[hashlib.sha256((p/f'density-{h}.json').read_bytes()).hexdigest() for h in hosts]
assert len(set(hashes))==1 and hashes==[r['common_sha256'] for r in facts]
balls=[read(f'arb-{h}.json') for h in hosts]
assert all(d['density_sha256']==hashes[0] for d in balls)
for name,h in zip(hosts,balls):
    assert h['host']==name and [m['bits'] for m in h['checks']]==[256,512]
    for m in h['checks']:
        assert len(m['angular_balls'])==214 and len(m['coefficients'])==21
        ctx.prec=m['bits']
        reference=balls[0]['checks'][1]
        assert m['angular_balls'].keys()==reference['angular_balls'].keys()
        for ij,value in m['angular_balls'].items():
            z=arb(value)
            assert z.is_finite() and z.overlaps(arb(reference['angular_balls'][ij]))
            assert z.rad()<arb(2)**(80-m['bits'])
        for label,x in m['coefficients'].items():
            assert arb(x['direct']).rel_accuracy_bits()>=m['bits']-80
            assert arb(x['direct']).overlaps(arb(balls[0]['checks'][1]['coefficients'][label]['closed']))
            assert x['accuracy']>=m['bits']-80
ctx.prec=256
points=[]
for host in hosts:
    s=set()
    for part in range(2):
        lines=Path(f'data/samples/{host}.{part}.txt').read_text().splitlines()
        s.update(tuple(x.split()[:2]) for x in lines)
    assert len(s)==224
    points.append(s)
assert len(set.union(*points))==668
summary={'distinct_points':668,'density_digest':hashes[0],'fields':{}}
with Path('coefficients.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['field','order','power_of_inverse_mass','p','q','p_over_pi_plus_q'])
    for n,r in read('density-alpha.json').items():
        for field,(u,v) in r['coefficients'].items():
            w.writerow([field,n,int(n)-4,u,v,balls[0]['checks'][1]['coefficients'][n+'_'+field]['closed']])
def uncertainty_probe(k,law,cut):
    # A finite-grid perturbation invisible to the projection. The half-ranges
    # are used as independent allowances for this stress test only.
    s=np.load(f'data/inputs/rows_{k}.npz')['S']
    s=np.sort(s[s>=cut])
    hs=np.array([law['half_range'][np.argmin(abs(np.array(law['law_grid_s'])-x))] for x in s])
    u=s/20
    M=np.column_stack([np.ones_like(u),u,u*u,u*np.log(u),u*u*np.log(u)])
    corners=np.array(list(product([-1,1],repeat=5))).T
    best=None
    for indices in combinations(range(len(s)),5):
        ix=list(indices)
        w=np.linalg.solve(M[ix],hs[ix,None]*corners)
        for v in w.T:
            if np.all(abs(M@v)<=hs*1.00001) and (best is None or v[0]>best[0]):best=v
    assert best is not None
    best*=.999
    # Recheck at 256 bits on the stored binary64 inputs.
    rel=[]
    for x,err in zip(s,hs):
        t=arb(float(x))/20
        value=sum(arb(float(b))*z for b,z in zip(best,[1,t,t*t,t*t.log(),t*t*t.log()]))
        assert abs(value)<arb(float(err))
        rel.append(float(value)/err)
    return dict(cut=cut,s=s.tolist(),coefficients=best.tolist(),half_range=hs.tolist(),fraction=rel,
                invisible_delta_kappa_1e3=best[0]*1000)
def limits(x):return [float(min(x)),float(max(x))]
def archived(k):
    z=(a/f'z1_{k}.txt').read_text().splitlines()
    z=[(r.split()[1],float(r.split(' kappa ')[1].split('(')[0])) for r in z]
    assert len(z)==36
    A,B,C=[[v for key,v in z if key==j] for j in 'ABC']
    small=[v for v in C if k!='p' or v>-14.27]
    shift=100*(np.array(B)/A-1)
    pv=(a/dict(s='pvc_s.txt',p='pv_p20.5.txt',d='pvc_d.txt')[k]).read_text()
    corrected=[float(x) for x in re.findall(r'corrected (-[0-9.]+)',pv)]
    assert len(corrected)==10
    free=(a/f'w_{k}').read_text().splitlines()
    f=[float(r.split('sa9: fitted ')[1].split('(')[0]) for r in free if ' a8 ' in r]
    assert len(f)==6
    return dict(old=limits(A),sign_corrected=limits(B),a68=limits(C),a68_selected=limits(small),
        reduction_factor=np.ptp(A)/np.ptp(small),all_factor=np.ptp(A)/np.ptp(C),
        sign_change_pct=limits(shift),sign_median_abs_pct=statistics.median(abs(shift)),
        pv=limits(corrected),pv_span_pct=100*np.ptp(corrected)/abs(statistics.mean(corrected)),
        free_a8=f,free_a8_selected=limits([x for x in f if abs(x)>1e-6]))
for k,ref,width in [('s',-.5643,.001),('d',-2.034,.005),('p',-14.15,.05)]:
    src=read(f'fit-{k}.json')
    grid=src['law_grid_s']
    tests=src['withdrawal']
    fits=src['fits']
    selected=[0,1,2,3,6,7]+([8] if k!='p' else [])
    def ran(sub):
        return limits([u['kappa_or_first_light'] for j in sub for u in fits[j]['members']])
    def e(i):return statistics.median(x['kappa_or_first_light'] for x in fits[i]['members'])
    assert abs(e(0)-ref)<width
    m=fits[0]['retuned_last'];flip=fits[0]['flip_c6']
    g={str(v):[z,err,abs(100*err/z)] for v,z,err in zip(grid,src['median'],src['half_range'])}
    d=dict(reference=ref,relative_width_pct=100*width/abs(ref),members=len(src['labels']),
        full_order=len(fits[0]['members']),baseline=e(0),preferred=ran(selected),early=ran([4,5,14,15]),
        short=e(9),all_rows=e(11),low_tail_order=e(12),early_tail=e(8),
        max_shift_pct=max(abs(x['pct_shift']) for x in tests),
        worst_single_grid_span_pct=max(100*np.ptp(ran([j]))/abs(e(j)) for j in selected),
        flip_kappa=flip['kappa_or_first_light'],flip_pct=100*(flip['kappa_or_first_light']/m['kappa_or_first_light']-1),
        delta_logev=m['log_evidence']-flip['log_evidence'],
        archive=archived(k),stress=[uncertainty_probe(k,src,cut) for cut in (12,14)],
        law_grid_E_half_pct=g,holdout=tests)
    print(k,{n:v for n,v in d.items() if n not in ['holdout','law_grid_E_half_pct','stress']})
    print('stress', [v['invisible_delta_kappa_1e3'] for v in d['stress']])
    print('grid',[(s,round(v[2],4),f'{v[0]:.6g}') for s,v in g.items() if float(s) in [7.29,9,10,14,16,20,22,100,400]])
    summary['fields'][k]=d
(p/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
