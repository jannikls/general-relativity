"""Cross-check raw executions and regenerate tables in the package root."""
from pathlib import Path
import hashlib, re, csv, json,io
if not __debug__: raise RuntimeError("Enable assertions")
from decimal import Decimal as D,getcontext
from flint import arb,ctx
ctx.prec=620
getcontext().prec=90
hosts=['arm64','x86_a','x86_b']
ballpat=r'\[[^\]]+\]'
results=[];stats={};rad=[];spreads={};rvals={}
for root,ncases in [('logs',28),('odd_logs',6)]:
    odd=root=='odd_logs'; info=stats[root]={}
    for h in hosts:
        path=Path(root)/h
        t=(path/'run.log').read_text()
        assert 'runtime error:' not in t
        if t.count('failed []')!=4:
            assert h=='x86_a' and t.count('failed []')==3
            # For an incomplete summary, require a clean replay with matching hashes.
            replay=(path/'exit-replay.txt').read_text()
            observed=dict(re.findall(r'(sanitize_512_\d+.log) 0 (\w{64})',replay))
            assert len(observed)==ncases and f'verified exits {ncases} ' in replay
            for name,digest in observed.items():
                assert hashlib.sha256((path/name).read_bytes()).hexdigest()==digest
                assert (path/name).read_bytes()==(Path(root)/'x86_b'/name).read_bytes()
            t+=replay.split('verified exits')[-1]
        files=re.findall('^([0-9a-f]{64}) ([a-z0-9._]+)$',t,re.M)
        assert len(files)==(8 if odd else 5)
        for digest,name in files:
            if odd and name=='main.cpp':name='odd_main.cpp'
            assert hashlib.sha256((Path('src')/name).read_bytes()).hexdigest()==digest,name
        info[h]=dict(files=len(files),peak_RSS_sample=max(map(int,re.findall('RSS bytes (\\d+)',t)),default=None))
    for k in range(ncases):
        records=[]; balls=[]; table={}
        for h in hosts:
            for bits in (256,512):
                for binary in ['release','sanitize']:
                    path=Path(root)/h/f'{binary}_{bits}_{k:02}.log'
                    tx=path.read_text();ls=tx.splitlines()
                    assert ls[-1]==f'PASS {k}' and ls[0].startswith(f'ARB {bits} FLINT ')
                    assert len(ls)==(8 if odd else 11)
                    info[h]['flint']=ls[0].split()[-1]
                    st=ls[1].split()
                    assert int(st[1])==k
                    vals=list(map(arb,re.findall(ballpat,tx)))
                    assert len(vals)>=3
                    for row in balls:
                        assert len(vals)==len(row) and all(x.overlaps(y) for x,y in zip(vals,row)),(path,vals,row)
                    balls.append(vals)
                    if not odd:
                        radius=list(map(D,ls[4].split()[1:]));assert max(radius)<D('1e-20')
                        rad.append([bits]+radius)
                    raw=[x.split() for x in ls if x.startswith('RAW ')]
                    assert [int(r[1]) for r in raw]==[10**6,10**7,10**8]
                    out=ls[-2].split();assert out[0]=='LIMIT'
                    def limit(col):return sum(u*D(r[col]) for u,r in zip([1,-20,100],raw))/81
                    for offset in range(2):
                        v=limit(2+offset)
                        assert abs(v-D(out[(1 if odd else 6)+offset]))<D('1e-16')
                        if not odd:assert abs(limit(4+offset)-D(out[1+offset]))<D('1e-16')
                    lim=tuple(map(D,out[1:3]))
                    observations=tuple(D(r[j]) for r in raw for j in range(2,4 if odd else 6))+lim
                    records.append(observations)
                    assert D(out[3])<D('2e-11')
                    if odd:
                        assert abs(D(out[4])+D('0.72'))<D('2e-8')
                    else:
                        target=list(map(D,ls[5].split()[1:]))
                        err=sum((t-v)**2 for t,v in zip(target[:2],lim)).sqrt()
                        assert abs(err-D(out[3]))<D('1e-17')
                        if k<20:
                            rvals[k]=(limit(2),limit(3))
                        assert abs(D(out[5])-4*(-1)**int(st[6]))<D('0.0001')
                    if h=='arm64' and bits==512 and binary=='release':
                        if not odd:
                            table=dict(id=k,field=st[2],Mw=str(D(st[3])/100),i=st[4],j=st[5],c=st[6],normalization='S/K',
                              re=out[1],im=out[2],expected_re=str(target[0]),expected_im=str(target[1]),antipodal_re=str(target[2]),antipodal_im=str(target[3]),error=out[3])
                        else:
                            w=D(st[3])/100
                            B=D(str(vals[2].mid().str(35,radius=False)))
                            expected=D(str(vals[1].mid().str(35,radius=False)))
                            assert abs(-B/6-expected)<D('1e-30')
                            table=dict(id='odd'+str(k),field=st[2]*2,Mw=str(w),i=2,j=2,c=3,normalization='S/w',
                              re=format(lim[0]/w,'.18g'),im=format(lim[1]/w,'.18g'),expected_re=str(expected/w),expected_im='0',
                              antipodal_re=str(expected/w),antipodal_im='0',error=out[3])
        spread=max(max(a)-min(a) for a in zip(*records))
        assert spread<D('1e-13'),(root,k,spread)
        table['max_spread']=str(spread)
        results.append(table)
    print(root,'runs',12*ncases,'PASS. All printed balls overlap pairwise.')
for b in (256,512):
    print(b,'max radii in RAD column order',*[max(r[i] for r in rad if r[0]==b) for i in range(1,7)])
for name,rows in [('axial GR',results[:25]),('Maxwell',results[25:28]),('odd',results[28:])]:
    print(name,'max residual',max(D(z['error']) for z in rows),'max spread',max(D(z['max_spread']) for z in rows))
# Polarization scan. Project measured complex amplitudes independently for each c.
polars=[]
for k in range(0,20,2):
    for V,U in [(1,0),(0,1),(3,4),(-4,3),(0,0)]:
        def meas(j):return U*rvals[j][0]+V*rvals[j][1]
        A=meas(k)*3/D(5).sqrt();B=meas(k+1)
        resid=A+30*D(5).sqrt()*B
        assert abs(resid)<D('2e-11')
        polars.append([results[k]['Mw'],V,U,A,B,resid,A/B if B else 'undefined'])
with io.StringIO(newline='') as f:
    o=csv.DictWriter(f,fieldnames=results[0].keys());o.writeheader();o.writerows(results)
    assert f.getvalue().encode()==Path('cases.csv').read_bytes()
with io.StringIO(newline='') as f:
    o=csv.writer(f);o.writerow(['Mw','V','U','S20_over_sqrt4pi_div3','S40_over_sqrt4pi_div3','residual','ratio'])
    o.writerows([[format(v,'.18g') if isinstance(v,D) else v for v in row] for row in polars])
    assert f.getvalue().encode()==Path('polarizations.csv').read_bytes()
print('50 cross-product tests, max absolute residual',max(abs(v[-2]) for v in polars))
print(json.dumps(stats,indent=2))
