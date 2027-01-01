"""Run in a remote working directory containing copies of all result logs."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import arb as R, acb as C, ctx
from pathlib import Path
from modes import jobs
import csv,re,json
ctx.prec=512
def data(path):
    meta,*rows=map(json.loads,Path(path).read_text().splitlines())
    return meta,rows
def out(path,header,rows):
    with open(path,'w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)
def mid(x,n=11): return R(x).mid().str(n,radius=False)
refs={}
for file in ['qc.log','qd.log']:
    for l,m,x,y in re.findall(r'l=(\d+) m=([-+]\d+) Mw = (\S+) (\S+)i ',Path(file).read_text()):
        refs[int(l),int(m)]=C(x,y)
assert len(refs)==14
print('input: 14 reference branches')
modes=[]
budgets=[]
for h,host in [('setA','runA'),('setB','runB'),('setC','runC')]:
    for bits in (256,512):
        file=f'{h}-{bits}'
        meta,rows=data(file+'.jsonl')
        assert meta['host']==host and meta['bits']==bits and meta['threads']==1
        assert [(a['case'],a['l'],a['m']) for a in rows]==[x[:3] for x in jobs]
        spectral_meta=meta
        for row in rows:
            assert 0<=R(row['ang'])<R('1e-45') and R(row['jac'])>0
            assert R(row['shoot'])>=0 and abs(1+R(row['z'][1])*R(row['decay']))<R('1e-14')
        modes.append(rows)
        meta,pn=data(file+'-PN.jsonl')
        assert meta==dict(host=host,bits=bits,threads=1,n=4096) and len(pn)==9
        budgets.append(pn)
        for suffix in ['check','infinite']:
            content=Path(file+'.'+suffix).read_text().splitlines()
            infinite=suffix=='infinite'
            assert len(content)==17 and content[-1]=='PASS 14 '+('infinite' if infinite else 'finite')+' systems'
            assert content[0]==str(spectral_meta)+(' n 100000 size 62' if infinite else '')
            for line,a in zip(content[2:16],rows):
                l,m,*bounds=line.split('\t')
                assert (a['l'],a['m'])==(int(l),int(m))
                nums=list(map(R,bounds))
                assert len(nums)==(9 if infinite else 6)
                assert all(x.is_finite() and x>0 for x in nums) and all(x<1 for x in nums[-2:])
                if suffix=='infinite': assert nums[2]<1
            if suffix=='infinite':
                print(file,'max tail, step/r, lip',*[mid(max(R(k.split('\t')[j]) for k in content[2:16]),7) for j in [4,-2,-1]])
        print(file,'worst ODE',mid(max(R(x['shoot']) for x in rows[:14])),
              'angular',mid(max(R(x['ang']) for x in rows[:14])),
              'min shift control',mid(min(R(x['control']) for x in rows[:14])))
table=[]
for run in zip(*modes):
    a=run[-1]
    l,m=a['l'],a['m']
    z=C(*a['z'])
    diff=R(0) if all(r["z"]==a["z"] for r in run) else max(abs(C(*r['z'])-z) for r in run)
    diffL=R(0) if all(r["L"]==a["L"] for r in run) else max(abs(C(*r['L'])-C(*a['L'])) for r in run)
    assert diff<R('1e-56') and diffL<R('1e-56')
    assert all(R(x['control'])>R('1e-14') and R(x['shoot'])<R('1e-21') for x in run)
    if a['case']=='sol':
        dev=abs(z-refs[l,m])
        assert dev < R(['3e-10','3e-14','5e-17','5e-18'][l]) and z.imag < -R('1e-6')
        assert max(R(x['shifts'][-1]) for x in run)<R('3e-19')
    else: dev=R(0)
    table.append([a['case'],l,m,mid(z.real,20),mid(z.imag,20),mid(a['decay']),mid(diff,4),mid(diffL,4),
                  mid(dev,6) if a['case']=='sol' else '',a['shifts'][-1],a['shoot'],a['control']])
out('modes.csv',['case','ell','m','Re','Im','tau','dz_across','dLambda_across','dz_reference','last_shift','shoot','control'],table)
assert abs(C(*modes[0][-1]['z'])-C('.483644','-.096759'))<R('.000001')
sol=C(*modes[0][6]['z'])
kerr=C(*modes[0][16]['z'])
print('sol, Kerr, freq and decay ratios',sol.str(16),kerr.str(16),mid(sol.real/kerr.real),mid(kerr.imag/sol.imag))
meta,fine=data('fine-PN.jsonl')
assert meta['n']==8192 and meta['bits']==256 and meta['threads']==1 and len(fine)==9
def overlap(x,y):
    if isinstance(x,str) and x not in ('LVK','LISA','ET'): assert R(x).overlaps(R(y)),(x,y)
    elif isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x: overlap(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y): overlap(a,b)
    else: assert x==y
for pn in budgets: overlap(budgets[0],pn)
snrs=[]
fisher=[]
diffs=[]
ferr=[]
for a,b in zip(budgets[0],fine,strict=True):
    name=[a['det'],*a['masses']]
    assert name==[b['det'],*b['masses']]
    for key,pair in a['fisher'].items():
        fisher.append(name+[key]+list(map(mid,pair)))
        ferr.extend([abs(R(y)/R(x)-1) for x,y in zip(pair,b['fisher'][key])])
    if 'fit' not in a:
        assert name==['LISA',1e6,10]
        continue
    f=a['fit']
    assert R(f['ff'])>=R('.945') and R(f['ff_cap'])<=R('.9979595')
    assert R(f['snr'])>9 and R(f['snr_cap'])<47
    assert abs(R(f['old_ff'])-R(f['ff']))<R('.00005')
    assert R('2.985')<R(f['mc_ratio'])<R('4.373')
    diffs.append(abs(R(f['ff'])-R(b['fit']['ff'])))
    snrs.append(name+list(map(mid,a['band']))+[mid(a['dip_start']),mid(a['time_ratio'])]+
                [mid(f[k]) for k in ('old_ff','mc_ratio','eta','fit_isco','ff','ff_cap','snr','snr_cap')])
assert len(snrs)==8 and len(fisher)==90
out('ff.csv',['det','m1','m2','lo','hi','initial_B/v2','time_ratio','replay_ff','Mc_ratio','eta','fit_isco','ff','cap','snr_low','snr_high'],snrs)
out('fisher.csv',['det','m1','m2','term','phase_hi','SNR2','SNR6'],fisher)
print('six PN grids agree, including Fisher. Max doubling FF change',mid(max(diffs)),'max Fisher fractional change',mid(max(ferr)))
assert max(diffs)<R('1e-5') and max(ferr)<R('1e-4')
print('PASS')
