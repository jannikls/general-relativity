"""Verify the finite response and proof records. Run without -O."""
from pathlib import Path
import re, json, hashlib, subprocess, sys
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Run without -O")
root=Path(__file__).resolve().parent
E=root/'data'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def shared(k):return (E/(k+'.txt')).read_text().splitlines()
def read(k):return json.loads((E/(k+'.json')).read_bytes())
def replay(name):
    cmd=root/name
    return subprocess.check_output([sys.executable,'-B',cmd.name],cwd=cmd.parent)
def formal():
    d=read('stress')
    r=read('main')
    assert 'version 4.37.1,' in r['version']
    assert len(shared('exchange'))==5 and all('depends on axioms: [propext, Classical.choice, Quot.sound]' in x for x in shared('exchange'))
    assert all(re.fullmatch('[a-f0-9]{64}',d[k]) for k in ('control','mutations'))
    assert d['control']!=d['mutations']!=r['faults_sha256']
    names=set()
    for mod,count in dict(Prelude=0,Scheme=13,Families=5,Toda=16,Rows=189).items():
        p=root/'lean'/(mod+'.lean')
        assert sha(p)==r['digests'][mod]
        s=p.read_text()
        assert not re.search(r'\b(sorry|sorryAx|admit|native_decide|axiom|unsafe)\b',s)
        theorems=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(theorems)==count
        if mod=='Families':assert set(theorems)=={'family0','family2','family4','family02','family04'}
        names.update(theorems)
    assert len(names)==223 and names==set(r['accepted'])==set(r['mutants'])==set(d['errors'])
    for n in names:
        assert set(r['accepted'][n])<={'propext','Quot.sound','Classical.choice'}
        for diag in (r['mutants'][n],d['errors'][n]):
            assert diag and all(m.startswith(('unsolved goals','ring failed','Type mismatch','Tactic `apply` failed','Tactic `rewrite` failed')) for m in diag)
    print('Lean receipt reproduced, 223 originals, 223 positive controls and two rejected sets of 223')
def docs_and_data():
    load=shared
    grid=load('grid')
    assert len(grid)==91
    tilted,*standard=map(json.loads,grid[63:])
    controls=shared('controls')
    assert controls[:len(shared('compared'))]==shared('compared')
    summary=list(map(json.loads,controls[:27]))
    assert all(a['legs']==b['legs'] for a,b in zip(standard,summary,strict=True))
    assert replay('chart/readout.py')==(E/'orderings.jsonl').read_bytes()
    assert shared('physics')[-18:]==(E/'gaunt.jsonl').read_text().splitlines()
    records=load('physics')
    assert len(records)==39 and records[0]=='Arb 384 bits, 63 boxes, absolute deviation < 2^-80'
    tests=list(map(json.loads,records[1:]))
    methods={x['id']:x for x in tests[:20]}
    assert set(methods)=={0,3,4,5,6,7,8,10,11,12,13,14,16,17,18,20,21,23,'tilt','STF'}
    tilt=methods.pop('tilt')
    for k in ('H','Hm','gram','rP','rD','grams','sym','ms','projected','delta','v2','ct2','evPrime','rawPrime','Iprime'):
        assert tilt[k]==tilted[k],k
    assert tilt['I0']==tilted['I0']+['0']*6
    gram=load('gram')
    assert {**json.loads(gram[0]),'order':tilted['order']}==tilted
    assert [r.split() for r in gram[1:]]==[v for j in ['0','2','4'] for v in tilt['jets'][j]]
    assert load('kernels')==[f'{l} Reduced direct and crossed kernels agree' for l in range(2,17)]
    cols=methods.pop('STF')
    assert cols['kept']==tilted['b'] and cols['fit']==['8/315','-8/315','-76/4725']
    assert cols['columns'][-1]==['0','-576','1152'] and cols['wrong_weight']=='-70528/18375'
    assert methods[0]['tensors']['3'][:3]==['128/189','64/63','2/35']
    assert methods[3]['tensors']['2'][:3]==['0','48/35','1/5']
    assert methods[3]['tensors']['4'][0]=='-32/495' and methods[6]['tensors']['4'][0]=='-112/165'
    assert methods[14]['tensors']['3'][:2]==['128/189','0']
    for i,x in methods.items():
        assert sorted(x['legs'].split(','))==sorted(summary[i]['legs'].split(','))
        for k in ('sym','ms','delta'):assert x[k]==summary[i][k],(i,k)
        if i!=14:compare_strong(x,standard[i])
    assert [x['l'] for x in tests[20:35]]==list(range(2,17))
    assert all(len(x['gaunt'])==5 for x in tests[20:35])
    rad={(q['a'],q['b'],q['J']):q['radial'] for q in map(json.loads,controls[27:36])}
    assert {(q['pair'][0],q['pair'][1],j):v for q in tests[35:] for j,v in enumerate(q['radial'],2)}==rad
    print('All 27 standard rows and tilted row reproduced, independent harmonic and Cartesian check passed')
    return standard,summary,methods
def compare_strong(x,r):
    assert x['legs']==r['legs']
    y=x['strong']
    for key,k in [('H','horizon'),('rawPrime','IprimeRaw'),('Iprime','Iprime'),('ms','ms')]:
        assert y[key]==r[k],(x['id'],k)
    assert y['I0']==r['I0']+['0']*(21-len(r['I0']))
def alternatives():
    p=shared('perturb')
    assert len(p)==28 and p[8:]==shared('physics')[1:21]
    shear=list(map(json.loads,p[:4]))
    assert [z['shear'] for z in shear]==['-1','0','1/12','1']
    assert all((z['linear'],z['ct2'],z['delta'])==('-24576/6125','-36864/6125','768/6125') for z in shear)
    higher=list(map(json.loads,p[4:8]))
    assert [v['probes'] for v in higher]==[[2,2],[2,3],[3,2],[3,3]]
    assert higher[0]['minus']=='-6999264/148225' and higher[1]['plus']=='-1624969728/55110055'
    for v in higher:
        line=' '.join(map(str,v['probes']))+' Hessian [0..4] 0 0 '+v['H2']+' 0 '+v['H4']
        assert line in shared('controls')
    print('Higher precision, vector projector and six-leg controls passed')
def ordering(standard,summary,methods):
    rotated=list(map(json.loads,shared('rotate')))
    audit=list(map(json.loads,(E/'orderings.jsonl').read_text().splitlines()))
    assert len(rotated)==19 and len(audit)==47
    ids=[4,5,7,8,9,9,10,11,12,13,14,16,23,24,24,25,25,26,26]
    for j,(r,v) in enumerate(zip(standard+rotated,audit[:-1],strict=True)):
        i=j if j<27 else ids[j-27]
        assert v['id']==i and all(v[k]==summary[i][k] for k in ('ms','sym','fac','delta'))
        assert r['ms']==v['ms']
        if j<27:assert v['Fminus']==summary[i]['Fminus']
        else:
            assert r['legs']==v['labels'] and sorted(r['legs'].split(','))==sorted(summary[i]['legs'].split(','))
            assert r['residues']==v['poles']
            if i==14:compare_strong(methods[14],r)
    assert audit[-1]['empty']==[4,5,7,8,9,10,11,12,13,14,23,24,25,26]
    exposed=sorted(set(i for i,r in zip(ids,rotated) if r['residues']))
    assert exposed==audit[-1]['exposed']==[5,8,9,10,11,14,16,23,24,25,26]
    assert audit[-1]['remaining']==[4,7,12,13]
    assert audit[-1]['badWeight']==[0,3,6,17,18,19,20,21,22]
    assert audit[-1]['rawDiff']==[0,1,17,18,19,20,21,22]
    assert {v['id'] for v in audit[27:-1] if v['badWeight']}=={9,14,25}
    print('19 reordered rows verified. Newly exposed source poles in',exposed)
def interior():
    a=read('interior')
    assert a['arb']==3411 and a['nut'] and a['swaps']==860 and a['different']==23
    assert a['ricci']['pairs']==903 and a['ricci']['axialFault']['(0, 1)']=='{3: -99225/5408}'
    assert len(a['fits'])==12 and sum(map(len,a['rows'].values()))==326
    for name,table in a['rows'].items():
        co=list(map(F,a['fits'][name]))
        for legs,(op,q,P) in table.items():
            assert len(op)==len(co)
            assert F(q)==sum(x*F(y) for x,y in zip(co,op))==sum(F(x)/(j+1) for j,x in enumerate(P) if j%2==0)
    assert a['ward']=={'2222':[680,672,0,0],'2224':[936,912,0,0],'2233':[1080,1072,0,1072]}
    assert a['binary']==['108','162','81','216/5','64/525']
    assert a['dimensionalFit']==['8/315',None,'-76/4725']
    assert a['noContact']=='8192/99225'
    assert a['changed']==62 and a['mismatch']==['-64/893025','64/130977','-512/1964655']
    print('Interior, 326 integrated polynomials and 12 operator projections verified')
def extensions():
    codes='gauges challenges extensions'.split()
    def rows(k):return list(map(json.loads,(E/(k+'.jsonl')).read_text().splitlines()))
    import io,contextlib
    sys.path.insert(0,str(root/'chart'))
    with contextlib.redirect_stdout(io.StringIO()):
        from readout import extract
    gauges,challenges,extra=map(rows,codes)
    for k,data in zip(['inputs','challenges','extensions'],[gauges,challenges,extra]):
        assert [x.split() for x in (root/'chart'/k).read_text().splitlines() if x.strip()]==[[r['legs'],str(r['gauge'])] for r in data]
    assert len(gauges)==21 and len(challenges)==3 and len(extra)==5
    for i,r in enumerate(gauges):
        o=extract(r)
        assert [o['sym'],o['ms']]==[read('interior')['bridge'][i][2],r['ms']]
    for r,s in zip(challenges,read('interior')['extra']):
        o=extract(r)
        assert s==[r['legs'],o['sym'],o['fac'],o['delta']]
    out=list(map(extract,extra))
    assert [F(r['ms'])/F(r['sym']) for r in out[:4]]==[F(11,10),F(36,35),F(3640591,3427760),F(12858759,11428760)]
    assert out[-1]['delta']=='-4352/3781960875'
    print('21 gauge and matching rows, three additional test rows and five extensions verified')
def strict():
    assert replay('physical/combine.py')==(E/'predictions.json').read_bytes()
    assert replay('physical/compare.py')==(E/'verification.jsonl').read_bytes()
    for d,counts in zip(map(json.loads,(E/'verification.jsonl').read_text().splitlines()),[(186,155,79)]*2+[(11,10,8)],strict=True):
        events=[e for r in d['results'] for e in r['vertices']]
        nonzero=[e for e in events if F(e[-1])]
        assert (len(events),len(nonzero),sum(e[2] for e in nonzero))==counts
    a=read('predictions')
    assert [r['legs'] for r in a['rows']]==(root/'physical/rows').read_text().splitlines()
    for c,u in a['table'].items():
        x,s,m,t,v,g=map(F,u)
        assert x*s+t+v+g==m
    z=replay('physical/stress.py').decode()
    assert "'bare': 63, 'tensor_only': 61, 'no_vector': 49, 'omit_internal_weight': 49, 'wrong_flux': 49, 'no_scalar': 12" in z
    assert "middle column 5" in z
    print('75 ordered tests over each of two primes, 5 full rational records, 23 rational operators and negative controls verified')
def row_proofs(standard,summary):
    src=(root/'lean/Rows.lean').read_text()
    for i,(r,s) in enumerate(zip(standard,summary)):
        assert '-- '+r['legs']+'\n' in src
        for op,value in [('outer',r['horizon']),('mirror',s['Fminus']),('pp',r['point']),('matching',r['ms']),('reflection',s['sym']),('factor',s['fac'])]:
            line,=[v for v in src.splitlines() if v.startswith('theorem '+op+'_'+str(i)+' ')]
            assert ' = '+value+' := by' in line
        assert 'theorem law_%d : ((%s)-(%s) : ℚ) = (%s)*(%s)'%(i,s['ms'],s['delta'],s['sym'],s['fac']) in src
    print('189 Lean row statements tied to the Laurent records')
if __name__=='__main__':
    formal()
    standard,summary,methods=docs_and_data()
    ordering(standard,summary,methods)
    row_proofs(standard,summary)
    alternatives()
    interior()
    extensions()
    strict()
    print('PASS offline replay')
