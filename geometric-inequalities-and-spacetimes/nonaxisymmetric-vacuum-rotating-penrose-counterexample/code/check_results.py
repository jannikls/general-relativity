"""Read the completed run logs and reject missing cases or inconsistent verdicts."""
import csv,math,collections,pathlib
if not __debug__:
    raise RuntimeError("Run without -O so assertion checks are active")

packets={(m,e,k) for m in (2,3) for e,k in
         [(1e-15,.5),(.0002,.5),(.002,.32),(.006,.5),(.022,.5)]}
spin=dict(spin=.25,dilation=0,mixed=.5,fast=1.75,binary=.26,close=.48,tight=.30,
          trumpet=.40,triaxial=1.50,orbital=.45,highspin=12,hightrumpet=7)
cases={'controls':set(spin)-{'orbital','highspin','hightrumpet'},
       'high':{'highspin','hightrumpet'}, 'focal':{'binary','close','tight','orbital'}}

def check_row(r):
    for key,v in r.items():
        if key=='case':continue
        if key=='Q' and r.get('case')=='dilation':
            assert math.isnan(v)
        else:
            assert math.isfinite(v),key
    for key in ('Ham','Ham_over_eps','divT','step','exp','exp_projected','last_update'):
        if key in r:assert r[key]>=0
    if 'case' in r:
        j=spin[r['case']]
        assert r['J']==j and r['Area16']>0 and r['M']>0
        assert 0<r['rmin']<=r['rmax']
        if j:assert err(4*r['Area16']*(r['M']**2-r['Area16'])/j**2,r['Q'])<1e-11
        return
    m,e,k=r['m'],r['eps'],r.get('k',r.get('a_over_eps'))
    assert (m,e,k) in packets
    if 'k' in r:
        j,d,h=r['Jscaled'],r['dm'],r['da']
        assert r['N'] in (128,256,512) and r['L']==5*m
    else:
        j,d,h=r['J_over_eps2'],r['dM_over_eps2'],r['dArea16_over_eps3']
        assert r['N'] in (16,24,34) and r['L']==m*{16:3,24:5,34:7}[r['N']]
        assert err(r['M_over_eps'],2*k+e*d)<1e-13
        assert err(r['Area16_over_eps2'],4*k*k+e*h)<1e-13
        assert err(r['Ham'],e*r['Ham_over_eps'])<1e-12
        assert 0<=r['CK_over_eps']<1e-10 and 0<=r['flux_over_eps']<1e-10
    # Regression values for this bump, independent of the reported Q column.
    assert abs(j+{2:.262234883443394,3:.337159135855792}[m])<1e-11
    assert 0<d<1 and 0<=h<2*e
    q=4*(4*k*k+e*h)*e*(4*k*d+e*d*d-h)/(j*j)
    assert q>0 and err(q,r['Q'])<1e-12

def read(name):
    with open(name+'.csv') as f:
        return [{k:(v if k=='case' else float(v)) for k,v in row.items()} for row in csv.DictReader(f)]
def err(a,b):
    return abs(a-b)/max(abs(a),abs(b),1e-100)
def triple(table,fields):
    groups=collections.defaultdict(list)
    for r in table:groups[tuple(r[f] for f in fields)].append(r)
    for r in groups.values():
        assert len(r)==3 and r[0]['N']<r[1]['N']<r[2]['N']
    return groups
for group,num in [('refined',30),('controls',27),('focal',12),('high',6)]:
    A,B=[read(group+'_'+h) for h in ('arm','linux')]
    assert len(A)==len(B)==num
    diffs=[]
    for a,b in zip(A,B):
        check_row(a)
        check_row(b)
        if group=='refined':
            assert all(a[t]==b[t] for t in ('m','eps','a_over_eps'))
        assert a['N']==b['N'] and a['L']==b['L'] and a.get('case')==b.get('case')
        if a.get('case')!='dilation':
            assert math.isfinite(a['Q']) and math.isfinite(b['Q'])
            diffs.append(err(a['Q'],b['Q']))
            assert (a['Q']<1)==(b['Q']<1)
        if group!='refined':assert b['step']<1.e-11 and a['step']<1.e-11
    print(group,'rows per host',num,'max relative host Q difference',max(diffs))
    assert max(diffs)<1.e-9
    for table in (A,B):
        groups=triple(table,('m','eps','a_over_eps') if group=='refined' else ('case',))
        assert set(groups)==(packets if group=='refined' else {(s,) for s in cases[group]})
        for key,T in groups.items():
            r=T[-1]
            if group=='refined':
                assert all(x['neck_margin']>0 and x['shell_margin']>0 and x['far_margin']>0 for x in T)
                assert r['Ham_over_eps']<1e-10 and r['divT']<1e-10
                assert r['Ham']<T[0]['Ham'] and r['step']<1e-11
                assert err(T[1]['Q'],r['Q'])<1e-8
            else:
                if group=='controls' and key[0] in ('binary','close'):continue
                assert r['Ham']<1e-10 and r['exp']<1e-10,(group,key,r)
                if key[0]=='dilation':assert abs(r['M']-1)<1e-10
                else: assert r['Q']>1
spec=triple(read('refined_linux'),('m','eps','a_over_eps'))
weak=triple(read('weak'),('m','eps','k'))
assert set(spec)==set(weak)
print('m eps k     spectral_Q    FE_Q    relative_difference    Richardson_relative_difference')
for key,R in spec.items():
    T=weak[key]
    for row in T:check_row(row)
    q=R[-1]['Q'];fe=T[-1]['Q']
    assert all(r['last_update']<1e-11 and (r['Q']<1)==(q<1) for r in T)
    diff=[err(r['Q'],q) for r in T]
    assert diff[2]<diff[1]<diff[0] and diff[2]<3e-5
    rich=(4*fe-T[1]['Q'])/3
    assert err(q,rich)<2.e-8
    print(*key,q,fe,diff[-1],err(q,rich))
assert sum(r[-1]['Q']<1 for r in spec.values())==8
assert len(set(pathlib.Path(f'arb_{host}.txt').read_text() for host in ['arm','aux','linux']))==1
lines=pathlib.Path('arb_arm.txt').read_text().splitlines()
assert len(lines)==11 and lines[0]=='precision=256 bits'
for m,start in [(2,1),(3,6)]:
    assert lines[start].startswith(f'm={m} certificate ') and lines[start].endswith(' PASS')
    for i,n in enumerate((128,512,2048,8192),1):
        assert lines[start+i].startswith(f'P1 m={m} n={n} j=') and ' slope(k=1/2)=' in lines[start+i]
assert not any(x in ''.join(lines).lower() for x in ('nan','inf','fail'))
names=['scalar','laplace','trace','norm','momentum_t','momentum_1','momentum_2',
       'W2','flux2','W3','flux3','Brill curvature','Brill Laplacian',*(f'Brill spin {j}' for j in range(3))]
assert pathlib.Path('tensor.txt').read_text().splitlines()==['PASS '+n for n in names]
lean=pathlib.Path('lean.txt').read_text().splitlines()
assert lean[0].startswith('Lean (version 4.37.1,') and 'theorems 30' in lean and lean[-1]=='PASS'
assert len({x.split()[1] for x in lean if x.startswith('rejected ') and 'error:' in x})==14
print('PASS')

