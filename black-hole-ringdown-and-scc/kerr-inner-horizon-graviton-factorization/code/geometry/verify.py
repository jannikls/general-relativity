"""Re-validate all saved transcripts. Fail if a run, rejection or target is absent."""
import hashlib,re,csv,sys
from pathlib import Path
from flint import arb,ctx
ctx.prec=512
assert not sys.flags.optimize
hosts=('arm64','x86a','x86b')
configs=['rel 256','rel 512','san 256','san 512']
limits={500:(3,'.4949590','.013355','.0087897'),600:(5,'.4654331','.006276',None),700:(6,'.4040464','.023073',None),800:(7,'.3483651','.024927',None),900:(8,'.3062739','.035643','.0073168'),950:(9,'.2978810','.034472','.0077442'),956:(9,'.2987323','.043012','.0077466'),980:(10,'.3084083','.041639',None),990:(10,'.2941349','.046865','.0080495')}
# Check claims against the actual signed intervals and published subbands.
master=list(csv.DictReader(open('data/master.csv')))
assert len(master)==90 and len({r["Q100_s_l_w100"] for r in master})==90
expected={}
for row in master:
    key=row['Q100_s_l_w100']
    for col in ('Gamma','Ev'):
        if row[col]:
            val=arb(row[col])
            assert val.is_finite()
            expected[col.lower()+'_'+key]=val
assert len(expected)==144
# Endpoints in 0.001 units, panel count and omitted leading panels
windows={500:(330,3400,60,7),900:(700,1540,24,1),950:(760,1350,28,1),
         956:(780,1320,22,1),990:(910,1110,16,0)}
for job in ('master','lum','kerr','latitude','grid'):
    runs=[]
    for host in hosts:
        f=Path(f'logs/{job}-{host}.log').read_text()
        assert not any(t in f for t in ('AddressSanitizer','runtime error:','error:','UndefinedBehaviorSanitizer','Aborted','Exception:'))
        assert re.findall('^BEGIN (.+)$',f,re.M)==configs
        assert re.findall('^PASS (.+)$',f,re.M)==configs
        for cfg in configs:
            p=f.split('BEGIN '+cfg+'\n')[1].split('PASS ')[0]
            assert 'precision '+cfg.split()[-1] in p
            rows=re.findall(r'^(\w+) (\[.*\])$',p,re.M)
            assert all(arb(x).is_finite() for _,x in rows)
            z={k:arb(x) for k,x in rows};runs.append(z)
            if job=='master':
                assert len(rows)==144 and z.keys()==expected.keys()
                for k,v in expected.items():
                    assert z[k].overlaps(v),(host,cfg,k)
                for n,val in [(50,'.686782242358876'),(80,'.02304623562762517'),(95,'.0003659078841219112')]:
                    assert abs(z[f'ev_{n}_1_1_35']/arb(val)-1)<arb('1e-12')
            if job=='lum':
                assert len(z)==27
                for s,val in [(1,'8.18330542436299e-5'),(2,'3.36385478557754e-5'),(4,'3.83673992495972e-6')]:
                    assert abs(z[f'lum_{s}']/arb(val)-1)<arb('1e-14')
            if job=='kerr':
                assert {k for k in z if k.startswith('rejected_')}=={'rejected_2','rejected_3','rejected_4'}
                assert sum(k=='current_1' for k,v in rows)==sum(k=='det_ratio' for k,v in rows)==3
                assert z['rejected_4'].overlaps(arb('[.034913537047 +/- 1e-12]'))
                assert z['density_1000'].overlaps(arb('[0.5738540460 +/- 0.0000000001]'))
                for label in ('rejected_2','rejected_3'): assert not z[label].overlaps(z['density_1000'])
                for k,v in rows:
                    if k in ('current_1','det_ratio'):assert arb(v).contains(1)
                for spin,(l,band,low,_) in limits.items():
                    assert z[f'{spin}_pole']>arb(band) and z[f'{spin}_through_{l}']>arb(low)
                    assert z[f'{spin}_equator']>0
                assert z['density_1000']>arb('.573854046')
            if job=='latitude':
                assert len(z)==15
                for spin,(_,_,_,unif) in limits.items():
                    if unif:
                        assert z[f'{spin}_uniform']>arb(unif)
                        l,h,n,j=windows[spin]
                        start=arb(l*n+(h-l)*j)/(1000*n)
                        for suffix,want in [('left',start),('right',arb(h)/1000)]:
                            got=z[f'{spin}_{suffix}']
                            assert got.overlaps(want) and got.rad()<arb('1e-25')
            if job=='grid':
                assert 'rows appendix 171' in p and 'rows fresh 1184' in p and 'rows spectra 570' in p
                assert z['worst']>arb('.13')
    assert all(r.keys()==runs[0].keys() for r in runs)
    shared=0
    for k in runs[0]:
        if k.endswith(('_M','_quad_error','_uniform')):continue # method-dependent bounds
        a=runs[0][k]
        for r in runs[1:]:
            assert a.overlaps(r[k]),(job,k,a,r[k])
            a=a.intersection(r[k])
        shared+=1
    print(job,len(runs),'runs passed;',shared,'shared result labels intersect')
