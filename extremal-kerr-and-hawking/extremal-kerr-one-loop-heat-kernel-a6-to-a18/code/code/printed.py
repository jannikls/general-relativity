"""Check the Poppler raw text of the paper. Run at package root with the text and .bbl paths."""
if not __debug__: raise SystemExit("Disable optimized Python before verification")
from pathlib import Path
import math, json, re, csv, sys, statistics, collections
from fractions import Fraction as Q
import numpy as np
root=Path('certificates')
def read(name):return json.loads((root/(name+'.json')).read_text())
raw=Path(sys.argv[1]).read_text().replace('−','-')
pages=raw.split('\f')
if not pages[-1].strip():pages.pop()
for j,p in enumerate(pages[1:],2):
    assert p.splitlines()[0]==str(j),(j,p[:25])
text='\n'.join([pages[0]]+[p.split('\n',1)[1] for p in pages[1:]])
body,ref=text.split('[1] P. B. Gilkey,')
rx=re.compile(r'[0-9]+(?:\.[0-9]+)?')
numbers=rx.findall
bib=Path(sys.argv[2]).read_text()
bib=re.sub(r'\\href\{[^}]*\}', '',bib)
bib=bib.split(r'\bibitem')[1:]
assert len(bib)==31
refnums=[]
for j,part in enumerate(bib,1):
    refnums.extend([str(j),*numbers(part.split('}',1)[1])])
assert numbers('[1] '+ref)==refnums
assert len(re.findall('arXiv:',ref))==26
summ=read('summary')
f=summ['fields']
keys='sdp'
fits={k:read('fit-'+k) for k in keys}
rec=read('reconciliation')
density=read('density-alpha')
lean=read('lean')
log=Path('logs/regression.log').read_text()
receipts=Path('logs/verification.log').read_text()
def vals(pattern):return list(map(float,re.findall(pattern,log)))
tuned=vals(r'tuned baseline in 1e-3 (\S+)')
allrows=vals(r'tuned all_rows in 1e-3 (\S+)')
withdraw=vals(r'tuned worst withdrawal .* (\S+)\n')
fixed=vals(r'grid 0 median 1e-3 (\S+)')
le=vals(r'max logev delta (\S+)')
def midpoint(v):return float(v[1:].split()[0])
evidence=collections.defaultdict(list)
def add(n,source):
    for t in numbers(str(n)):evidence[t].append(source)
def val(x,d,source):
    t=f'{x:.{d}f}'
    add(t,source)
    return t
def checkrow(t,source):
    assert t in body.splitlines(),('missing',source,t)
    add(t,source)
def gridrow(t,n):checkrow(t,'table '+n)
labels=['Scalar','Weyl pair','Photon']
# Use signed rows and denominator strings, including zeros. Compare both exact independent listings.
csvrows=list(csv.DictReader(open('coefficients.csv')))
second=list(csv.DictReader(open('data/alternative/pairs.csv')))
assert len(csvrows)==len(second)==21
a={(r['field'],r['order']):(r['p'],r['q'],r['power_of_inverse_mass']) for r in csvrows}
assert len(a)==21
expected=[]
for row in second:
    k,n=row['field'],row['order']
    p,q,e=a[k,n]
    assert [p,q]==density[n]['coefficients'][k]==[row['p'],row['q']]
    assert int(e)==int(n)-4==int(row['power_of_inverse_mass'])
    expected.append((dict(scalar='Scalar ',weyl='Weyl ',photon='Photon ')[k] if n=='6' else '')+f'{n} {p} {q}')
assert body.split('Field 2n p q\n')[1].splitlines()[:21]==expected
for row in expected:gridrow(row,'III')
for n,d in density.items():
    terms=d['terms']
    gridrow(f"{n} {d['rank']} {d['held_out']} {len(terms)} {max(i+j for i,j,*_ in terms)}",'I')
    # Zero-mode coefficient from the independent Fourier formula in the paper.
    for i,j,_,_,_,_,v in terms:
        m=i+j-4
        term=Q(math.comb(m,j-2)*(1-[1,0,-1,0][(i-j)%4]),2**(m+1)*m) if j>=2 else 0
        assert Q(v)==term
for row in read('arb-alpha')['checks']:
    b=row['bits']; m=len(row['angular_balls']); r=min(t['accuracy'] for t in row['coefficients'].values())
    z=re.search(fr'{b} bits direct rational-path Acb {m} moments; min absolute bits (\d+) 21 energies min relative bits {r}',receipts)
    assert z and m==214
    gridrow(f'{b} {m}/{m} {z[1]} {r}','II')
for k,t in row['tests'].items():
    val(midpoint(t['ratio']),3 if k=='weyl' else 1,'exact ratio')
    val(midpoint(t['MHV_fraction_signed'])*100,4,'mixed fraction')
    val(midpoint(t['term12_over_term10_at_s4_abs']),3,'term growth')
    if 'balance_mu' in t:val(midpoint(t['balance_mu']),5,'two-term balance')
    if 'sign_change_mu' in t:val(midpoint(t['sign_change_mu']),12,'seven-term bracket')
for line in ('a 2/315 8/315 8/315','b 3/70 -38/105 -2/21','c 8/175 132/175 -58/175',
             'd 4/105 16/105 16/105','e 2/1575 -2/1575 1/525','f 2/525 -29/1050 -13/2100'):
    gridrow(line,'IV')
assert 'all six local A3,A4 identities hold' in receipts
for s in (7.29,9,10,14,16,20,22):
    arow=[str(s)]
    for k in keys:
        laws=f[k]['law_grid_E_half_pct']
        t=min(map(float,laws),key=lambda u:abs(u-s))
        assert abs(t-s)<1e-12
        arow.append('%.3f'%laws[str(t)][2])
    gridrow(' '.join(arow),'VI')
for i,k in enumerate(keys):
    name=labels[i]
    field=f[k];fit=fits[k]
    fs=fit['fits']
    tot=len(fit['tested']); keep=len(fit['labels']); full=sum(sum(t[:2])==5 for t in fit['labels'])
    gridrow(f'{name} {tot} {keep} {full}','V')
    assert len(fs)==16
    add(full*len(fs),'replication count')
    d=np.load('data/inputs/rows_'+k+'.npz')
    nr,nc=d['A'].shape
    gridrow(f"{name} {nr} ×{nc} {d['nu'][-1]:g} {fs[1]['first']}, {fs[0]['first']} {fs[0]['last']}",'VII')
    val(max(d['S'])**.5,1,'largest mass')
    power=[4,3,2][i]
    scale=10**(power-3)
    h=[.001,.005,.05][i]
    val(h/1000,[6,6,5][i],'absolute band')
    label=['Real scalar','Weyl pair','Maxwell photon'][i]
    cen=field['reference']*scale
    prec=[10,5,5][i]
    b=field['baseline']*scale; new=tuned[i]*scale
    assert round(b,3)==round(new,3)==round(cen,3)
    gridrow(f'{label} {cen:.3f}({prec}) ×10-{power} {b:.5f} ×10-{power} {new:.5f} ×10-{power} {100*h/abs(field["reference"]):.3f}%','VIII')
    t=name
    for cat in ['preferred','early']:
        lo,hi=field[cat]; t+=f' [{lo:.6f},{hi:.6f}]'
    gridrow(t+f' {field["worst_single_grid_span_pct"]:.4f}%','IX')
    table=name
    for st in field['stress']:
        num,e=('%.2e'%(st['invisible_delta_kappa_1e3']/1000)).split('e')
        table+=f' {num} ×10{int(e)}'
    gridrow(table,'XII')
    if i<2:
        val(field['max_shift_pct'],5,'baseline withdrawal')
        val(withdraw[i],5,'independent withdrawal')
    val(fs[0]['members'][0]['sigma']*10**(12-i),2,'noise')
    val(abs(fixed[i]-field['baseline']),6,'projection difference')
    val(le[i],1 if i<2 else 4,'evidence change')
    vals8=[v for v in rec['archived_model_replay'][k]['free_c8'] if abs(v)>1e-6]
    for v in (min(vals8),max(vals8)):
        val(v*10**[5,4,3][i],3,'free coefficient')
        if k=='d':
            exact=-1297/1209600/math.pi
            val(exact*1e4,4,'Weyl second term')
            val(100*(v/exact-1),1,'Weyl discrepancy')
    val(field['archive']['pv_span_pct'],3,'corrected ranges')
    val(field['archive']['reduction_factor'],2,'archived spans')
    val(rec['archived_model_replay'][k]['reduction_selected'],2,'replayed spans')
for label,key in [('s < 28','short'),('All rows','all_rows'),('p ≤ 8','low_tail_order'),('Early start','early_tail')]:
    gridrow(label+' '+' '.join('%.5f'%f[k][key] for k in keys),'X')
for k,s in [('s',10.24),('s',7.29),('d',11.9025),('d',8.7025),('p',10.24),('p',7.29)]:
    z=next(r for r in f[k]['holdout'] if abs(r['mu']**2-s)<1e-10)
    name=dict(s='Scalar ',d='Weyl ',p='Photon ')[k] if s>9 else ''
    gridrow(name+f'{s} {1000*z["withheld"]:#.6g} {1000*z["law"]:#.6g} {z["pct_law"]:+.3f}','XI')
for k,n in lean['files'].items():
    assert re.search(fr'^{k} {n} ',body,re.M)
    add(n,'table XIII')
assert lean['theorems']==sum(lean['files'].values())==160 and lean['sorry']==0
assert len(read('mutations')['rejections'])==51
assert len(Path('logs/upstream-mutants.log').read_text().splitlines())==35
assert len(set(l.split(':')[1] for l in Path('logs/extra.log').read_text().splitlines()))==7
# Fit diagnostics and non-tabular values.
p=f['p']; w=f['d']; ph=fits['p']['fits']
z=max(p['holdout'],key=lambda t:abs(t['pct_shift']))
assert z['mu']==1.7
for key,n in [('mu',1),('joint',12),('withheld',12),('pct_shift',5),('pct_shift',2)]:val(z[key],n,'photon withdrawal')
val(withdraw[2],3,'alternative withdrawal')
for v in [p['all_rows'],allrows[2]]:
    val(v/1000,10,'full angular range')
    val(v/1000,6,'full angular range')
assert p['all_rows']>p['reference']+.05
val((p['all_rows']-p['reference'])/.05,2,'displacement')
val(p['low_tail_order']/1000,8,'short tail')
for x in [-.05,.05]:val((p['reference']+x)/1000,5,'photon endpoints')
val(allrows[1]/1000,9,'full angular range')
val((w['reference']-.005)/1000,6,'Weyl endpoint')
val(ph[11]['members'][0]['sigma']*1e8,2,'all-row noise')
val(ph[8]['members'][0]['sigma']/ph[0]['members'][0]['sigma'],0,'noise ratio')
for v in p['archive']['free_a8_selected']:val(v*1e3,3,'archived photon')
val(p['archive']['all_factor'],2,'excluded fit restored')
val(min(p['archive']['a68']),2,'excluded fit')
val(rec['archived_model_replay']['p']['reduction'],2,'all fits')
val(w['archive']['sign_median_abs_pct'],4,'Weyl sign comparison')
val(min(w['archive']['sign_change_pct']),2,'Weyl sign change')
val(fits['d']['fits'][0]['retuned_last']['kappa_or_first_light'],6,'retuned Weyl')
for k,d in [('flip_kappa',6),('flip_pct',3),('delta_logev',3)]:val(w[k],d,'reversed sign')
val(min(vals('closest cutoff distance (\\S+)')),6,'ambiguity distance')
for n,x,e in zip(vals(r'max \|E-E_ref\| (\S+)'),[5.94,2.38,1.36],[-21,-20,-19],strict=True):
    assert 0<n<x*10**e
    val(x,2,'upper comparison threshold')
for x,d in [(p['reference']/1000,5),(w['reference']/1000,6),((p['reference']+3*w['reference'])/1000,6),
            ((.05+3*.005)/1000,6),(-.0349-p['reference']/1000,5),(-1.0075+7/12,7),(-.864+41/96,7),(51/4000,5)]:
    val(x,d,'matter and offset algebra')
for x in ['0.00412141287013','0.00672557953679','-1.000000000000']:
    assert x in Path('logs/offset-integral.log').read_text()
    add(x,'offset quadrature')
val(float(re.search('largest error in ULP (\\S+)',receipts)[1]),6,'rounding test')
for n,label in [
    ('0.2 0.002 0.01 0.999','fit definition and feasibility margin'),
    ('2.32 3.27 3.28 1.5','cited equation labels'),
    ('0.43 0.0349 0.0002 1.0075 0.864','conditional model inputs'),
    ('4.37.1','compiler version'),
    ('3.141592 3.141593','bounds on pi')]:add(n,label)
assert 3.141592<math.pi<3.141593
assert '4.37.1' in lean['version']
assert '0.43(2)' in body and '-0.020252' in body and '-0.014033' in body
assert '-0.01420,-0.01410' in body and '+8.44982%' in body
# Enumerate the remaining integral notation, reference numbers, indices and analytic inputs separately.
add('01 100 101 103 106','component indices, percent or powers of ten in plain text')
add('37 39 40 42 45 47 51 55 57 63 64 72 93 118 160 222 224 256 348 512 668','documented inventory, sample sizes and precisions')
add('48 60 64 70 74 76 96 105 113 116 120 132 168 175 180 288 296 315 360 384 509 525 637 720 1050 1120 1152 1200 1575 2100 2304 4000 5040 5243 6300 7560 9079 9119 9149 12000 26460 105840','analytic coefficients, conventions and exact arithmetic')
add('2027','publication date')
add(' '.join(map(str,range(36))),'formula indices, small integers, equation and citation labels')
assert len(re.findall(r'does not depend on any axioms',Path('logs/axioms.log').read_text()))==42
assert len(re.findall(r'depends on axioms: \[propext, Classical.choice, Quot.sound\]',Path('logs/axioms.log').read_text()))==118
assert sum(v[1] for v in read('exact-alpha')['verified_residues'].values())==348
def pts(folder):
    return {tuple(line.split()[:2]) for path in folder for line in path.read_text().splitlines()}
oldpts=pts(Path('data/samples').glob('*.txt'))
newpts=pts([Path('data/alternative/independent.txt')])
assert len(oldpts)==668 and len(newpts)==224 and not oldpts & newpts
assert all(x in body for x in ('-5.643(10)','-2.034(5)','-1.415(5)','-0.43(2)','-0.0140326664','-0.0140326357',
                              '-0.126907578932','-0.137631045345','-0.4241667','-0.4369167','-0.01409367',
                              '-0.002039045','-0.002039','+8.454%','+8.45%','-127.4','-914.9'))
rows=[]
refmode=False
for page,content in enumerate(pages,1):
    for line,txt in enumerate(content.splitlines(),1):
        if txt.startswith('[1] P. B. Gilkey,'):refmode=True
        for match in rx.finditer(txt):
            n=match[0]
            if page>1 and line==1:src='page sequence'
            elif refmode:src='ordered bibliography'
            else:src=' | '.join(dict.fromkeys(evidence[n]))
            sign=txt[match.start()-1] if match.start() and txt[match.start()-1] in '+-' else ''
            rows.append((page,line,match.start()+1,sign+n,src))
assert len(rows)==len(numbers(raw))
missing=[r for r in rows if not r[-1]]
if missing:raise ValueError(missing)
sealed=root/'printed-numbers.csv'
if sealed.exists():
    with sealed.open(newline='') as stream:
        oldrows=list(csv.reader(stream))[1:]
    assert [(int(t[0]),t[3]) for t in oldrows]==[(t[0],t[3]) for t in rows], 'Page or signed token sequence changed'
out=Path('printed-numbers.csv')
with out.open('w') as stream:
    writer=csv.writer(stream)
    writer.writerow(['page','line','column','digits','comparison'])
    writer.writerows(rows)
print('Numeric tokens',len(rows),'/',len(numbers(raw)),'pages',len(pages),'unmatched',len(missing))
print('All 13 tables, 21 signed pairs, 31 ordered references and all moment zero modes checked.')
print('Comparison labels identify candidate origins for repeated digits. Numeric coverage includes structural tokens.')
