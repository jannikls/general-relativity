"""Reconcile pdftotext -raw tokens with source records, including the seven generated tables.
Usage: python3 -B src/verify_numbers.py raw.txt manuscript.tex manuscript.bbl
Run src/tabulate_results.py first. The checked ledger labels every numeric occurrence.
"""
import csv, json, re, sys, hashlib
from decimal import Decimal as D
from collections import Counter
from pathlib import Path
if not __debug__: raise SystemExit('Run without -O')
raw,source,bbl=[Path(p).read_text() for p in sys.argv[1:]]
def receipt(s):return Path('receipts/'+s+'.txt').read_text()
def obj(s):return json.load(open('results/'+s+'.json'))
def select(s,start):
    a,=[r for r in receipt(s).splitlines() if r.startswith(start)]
    return a
def nums(s):return re.findall(r'\d+(?:\.\d+)?',s)
def signed(s):return re.findall(r'-?\d+(?:\.\d+)?',s.replace('−','-'))
def values(s):return [D(x) for x in re.findall(r'(?<![a-zA-Z])[-+]?\d+(?:\.\d+)?(?:e[+-]?\d+)?',s)]
reference={}
def add(tag,ss):
    for x in ss.split(): reference[x]=tag
def checks(tag,x,ss,direction='round'):
    x=D(str(x))
    for k in ss.split():
        y=D(k)
        cell=D(10)**y.as_tuple().exponent
        err=y-x
        if direction=='round':ok=abs(err)<=cell/2
        elif direction=='upper':ok=0<err
        else:ok=err<0
        if not ok: raise ValueError((tag,k,x,direction))
        reference[k]=tag+' '+str(x)+' '+direction
def line(prefix):return values(select('integration',prefix))
def table(k):return list(csv.DictReader(open('results/'+k+'.csv')))
def upper(k,x,ss):checks(k,x,ss,'upper')
def lower(k,x,ss):checks(k,x,ss,'lower')
f=table('frequencies')
sc=table('bin_scores')
p=obj('posterior'); q=obj('window'); r=obj('checks'); e=obj('summary')
ip=receipt('interval')
def ball(k):return D(re.search(re.escape(k)+r' \[([^ ]+)',ip)[1])
for i,shown in [(0,'1.97683'),(1,'3.95365'),(13,'27.67557'),(29,'59.30479')]:
    checks('frequency bin '+str(i+1),D(f[i]['f_Hz'])*D('1e9'),shown)
for i,n,s in [(0,15,'1.13309'),(1,14,'3.62589')]:
    checks('grid floor '+str(i+1),D(f[i]['grid_min'])*10**n,s)
checks('time span',1/D(f[0]['f_Hz'])/31557600,'16.03')
a,b=line('row area')
lower('row area',a,'0.9999959');upper('row area',b,'1.0000219')
for x,s in zip(line('fixed A quantiles'),['1.822066 1.82','2.311628 2.312 2.31','2.924365 2.92']):checks('amplitude',x*D('1e15'),s)
a,b=line('fixed lnZ')
checks('fixed lnZ',a,'-7.295976836');checks('floor',b,'-87.37792')
for n,z,bf in [(96,'-5.540246585','5.78767265'),(192,'-5.540246918','5.78767072'),(384,'-5.540246926','5.78767068'),(768,'-5.540246927','5.78767068 5.78767 5.79')]:
    _,a,b=line('Gauss order '+str(n))
    checks('Gauss lnZ',a,z);checks('Gauss BF',b,bf)
for k,ss in [('gamma','2.642 3.249 3.869'),('logA','-14.46 -14.20 -13.97')]:
    for x,s in zip(p['pl'][k],ss.split()):checks('free '+k,x,s)
for i,m,s in [(0,'bh','-1.218'),(0,'pl','0.594'),(7,'bh','-2.821'),(7,'pl','-0.287'),(1,'thin_mix_dr','-35.35'),(2,'thin_mix_dr','-35.35')]:
    checks('bin score '+m+str(i+1),sc[i][m],s)
for k,s in [('O3 flat Y','2.65651'),('O4a flat Y','1.28500'),('revised flat Y','1.79806 1.7980599')]:
    checks('flat '+k,ball(k)*D('1e9'),s)
checks('O3 flat',line('O3 flat')[0]*D('1e9'),'5.761985')
checks('O4a flat',line('O4a flat')[0]*D('1e9'),'2.787177')
checks('common screen',D('.679')**2*D('2.8'),'1.29091 1.2909148')
upper('revised',ball('revised flat Y')*D('1e9'),'1.7981')
for n,s in [(3,'410158.12'),(30,'4242.90')]:checks('root '+str(n),D(obj('arb_reference')['beta_'+str(n)].split()[0][1:]),s)
checks('acoustic area',r['sw_area'],'1.45539210');checks('envelope area',r['env_area'],'1.99963227')
upper('peak coefficient',D('1.67')*D('.11')/D('1.42')*10,'1.3')
upper('max floor ratio',max(ball('floor ratio '+str(i)) for i in range(1,31)),'0.00113125 0.001132')
a,b=line('DR non-GW')
checks('dark survival',a,'0.595065');checks('plateau lnZ',b,'-87.89701')
checks('minimum b',r['stress_min_beta_H'],'1988.44')
checks('stress ratio',D(str(r['stress_max_floor_ratio']))*10**5,'2.03')
for name,key,ss in [('relax_sw_dr','t','0.378'),('relax_sw_dr','dneff','0.275'),('relax_sw_vis','t','0.485'),('relax_sw_vis','dneff','0.0020'),('md','Pmax','1050')]:
    checks(name+' '+key,p[name][key][1],ss)
for x,s in zip(values(select('derived','dark and visible sound')),['3.45','7.04']):checks('median b',x,s)
for k,s in [('thin_mix_dr','-87.89719'),('relax_sw_dr','-15.7224'),('relax_sw_vis','-7.04489'),('hard','-7.37780'),('md','-6.82565')]:
    checks('primary '+k,e[k]['hd14']['logZ'],s)
for k,v,s in [('relax_sw_dr','strict','-18.3141'),('hard','all14','-7.790'),('md','all14','-6.918'),('hard','P01','-8.042'),('md','P01','-19.341'),('hard','perturbative','-7.58058'),('md','perturbative','-13.14526 -13.1453')]:
    checks('primary '+k+' '+v,e[k][v]['logZ'],s)
checks('primary sound error',e['relax_sw_vis']['hd14']['se'],'0.01671')
checks('primary capped error',e['md']['perturbative']['se'],'0.00967')
for v,s in zip(line('dark sound lnZ')[-4:],['-15.7233','-18.3146','0.0009','0.0018']):checks('independent dark sound',v,s)
for v,s in zip(line('pooled lnZ'),['-7.03964','-7.63630','-7.28541','0.00274','0.00442','0.00473','1.2922 1.29','0.7115','1.0106','0.0035','','','0.2233','0.1229','0.1746']):checks('visible integrations',v,s)
checks('pivot',ball('pivot')*10**17,'7.7314383')
checks('D2',ball('D2')*10**6,'1.0312824')
upper('low tilt',line('bin 2 low')[2]*10**11,'4.715')
checks('growth',ball('growth'),'22423639.41');lower('high tilt',ball('growth')/10**7,'2.24')
lower('D ratio',line('bin 2 low')[-2],'0.6568')
checks('bin 2 CDF',ball('CDF2'),'0.0001858181')
checks('f14 crossing',q['temperature_f14_GeV'],'1.110624')
for x,s in zip(q['hard_all14_tilt_before_budget'],['1.20338','3.06827']):checks('tilt crossings',x,s)
upper('f14 bound',values(select('derived','max edge'))[-1],'0.23')
for i,edge,delta,power,ll in [(0,'29.95868','0.003790 0.00379002','0.05972 0.0597232','-0.202'),(1,'2.56114','0.001076','0.86259',''),(2,'2.37371','0.017745','817.52','0.916')]:
    a=q['examples'][i]
    checks('edge',D(str(a['edge']))*10**(9 if i==0 else 6),edge)
    checks('radiation',a['DeltaN'],delta);checks('power',a['Pmax'],power);checks('likelihood',a['lnL'],ll)
upper('witness power',q['examples'][0]['Pmax'],'0.06')
v=[[D(y) for y in re.findall(r'\[([^ ]+) ',x)] for x in ip.splitlines() if x.startswith('bin ')]
checks('hard Y2',v[1][0]*10**10,'6.46535');checks('MD Y8',v[7][2]*10**9,'2.57101')
checks('MD CDF8',v[7][3],'0.014875')
lower('min CDF',min(x[1] for x in v),'0.17532');upper('max CDF',max(x[1] for x in v),'0.92094')
a=q['examples'][0]
for k,j,n,s in [('box14_P1',0,12,'0.672122'),('box14_P1',1,12,'2.954118'),('external',1,10,'1.06860'),('external_P1',1,11,'2.26043')]:
    checks('slice '+k,D(str(a[k][j]))*10**n,s)
checks('width',values(select('derived','tilt 2.25'))[-1],'0.643')
for x,s in zip(values(select('derived','edges nHz')),['74.01','104.82','142.91']):checks('edge boundary',x,s)
checks('CDF1',ball('CDF1'),'0.9785520');checks('CDF8',ball('CDF8'),'0.0235730')
lower('pair requirement',line('pair thresholds')[-4],'8.2207')
checks('minimum slope',line('min transfer')[0],'-0.29351')
checks('pair ratio',ball('ratio'),'7.35708');checks('pair coefficient',ball('edge8')*10**9,'2.55518')
for k,i,s in [('shape_sw',1,'1.27'),('shape_env',1,'1.21'),('thin_mix_dr_plus',0,'0.596'),('hard',0,'0.92'),('md',0,'1.60')]:
    checks('primary BF '+k,values(select('derived',k+' vs fixed'))[i],s)
for k,s in [('bh','-3.547'),('relax_mix_dr_plus','-1.117')]:checks('optimum '+k,obj('fits')[k]['ll'],s)
for k,j,s in [('thin_mix_dr','hd14','-80.601'),('thin_mix_dr','floor','-31.535'),('relax_sw_dr','hd14','-8.426'),('relax_sw_dr','noBudget','0.195')]:
    checks('stress '+k+' '+j,e[k][j]['logZ']-e['bh'][j]['logZ'],s)
checks('loss on addition',e['bh']['hd14']['logZ']-e['relax_mix_dr_plus']['hd14']['logZ'],'0.660')
for k,a,b,c,d in [('hard','-6.913','-6.418','0.501663','0.501667'),('md','-7.059','-5.860','0.468449','0.468475')]:
    checks('amplitude prior '+k,r[k+'_lnZ_logr_min_minus12'],a);checks('temperature prior '+k,r[k+'_lnZ_Tmax_100GeV'],b)
    checks('acceptance '+k,r[k+'_prior_fraction']['joint'],c);checks('flat acceptance '+k,r[k+'_prior_fraction']['flat_joint'],d)
for tag,z,c in [('False','-7.37790','-7.58092'),('True','-6.82552','-13.17386')]:
    vals=line('MD '+tag)
    checks('independent tensors',vals[0],z);checks('independent capped',vals[1],c)
checks('capped hard survival',line('MD False')[-1]*100,'81.6')
checks('broad SE',line('MD True')[-2],'0.00569')
pair=values(select('paired','paired averages'))
checks('conditional MD',pair[0],'-13.16857 -13.1686 -13.17');checks('conditional SE',pair[2],'0.00013')
checks('survival MD',line('capped MD conditional r lnZ and SE')[-1]*100,'0.18')
def floats(s):return [D(x) for x in re.findall(r'float64\(([-.0-9e+]+)\)',s)]
for x,s in zip(floats(select('paired','32 new')),['-13.17709','0.00519']):checks('fresh scrambles',x,s)
a,b=floats(select('paired','12 primary'))
checks('scatter',abs(pair[0]-a)/b,'2.4')
upper('paired spectra',max(D(s.split('relative Y ')[1].split()[0]) for s in receipt('paired').splitlines() if 'relative Y ' in s)*10**15,'2.9')
upper('fast integrals',max(D(str(r[k+'_fast_relative_error_median_max'][1])) for k in ('md','hard')),'0.000928')
upper('Chebyshev',line('Chebyshev')[-1]*10**14,'1.18')
for k,n,s in [('evidence',15,'7.1'),('rank',6,'3.7')]:upper('regeneration '+k,values(select('regeneration',k+' '))[-1]*10**n,s)

# Parameters, inequalities and values explicitly adopted from the cited papers.
add('experiment and citations','2.0 0.05 0.025 0.975 2.5 97.5 0.95 365.25 3.0856775814913673 0.17 2.99 1.8 3.1 2.4 3.9 2.8 -1.333 0.679 0.30 0.226 5.6 0.036 2.1 9.5493 4.37')
add('source prescription','0.005 0.0182 0.194 0.360 1.88 0.35 0.73 0.083 0.62 0.75 1.9 1.65 2.7 2.65 1.67 0.11 1.42 3.8 10.75 2.34865 3.931 2.435 6.582119569 1.35 2.25 1.2 0.0011 0.70 1.10 3.30 2.20 0.65')
add('constants in bounds and numerical methods','0.1 0.19 0.932 2.2 1.307 1.1 4.5 4.6 3.5 0.85 1.15 7.5 5.75 3.45 -10.6 1.4 1.7')
add('figure labels','0.5 0.3 0.6 0.9 1.5')
for k in reference:
    assert not k.startswith('-') or D(k)<0
num=re.compile(r'\d+(?:\.\d+)?')
pages=raw.split('\f')
if not pages[-1].strip():pages.pop()
assert len(pages)==33
for i,pg in enumerate(pages[1:],2):assert pg.split()[0]==str(i)
refstart=raw.index('[1] G. Agazie')
bib=raw[refstart:]
ids=[s.split()[0] for s in receipt('literature').splitlines()]
assert len(ids)==len(set(ids))==37
for ar in ids:
    assert bib.count('arXiv:'+ar)==1 and ('/abs/'+ar+'}') in bbl,ar
for tag in ['21844115','G2502630-v1','P2600217-v10','1989']:
    assert tag in bib and tag in bbl
assert list(map(int,re.findall(r'^\[(\d+)\]',bib,re.M)))==list(range(1,42))
# Verify signed numeric fields including row order. Match all columns as a contiguous sequence.
# Verify the powers of ten with their mantissas in the source and output.
mant=r'(\d+(?:\.\d+)?|\])'
intended=Counter(re.findall(mant+r'\\ten\{(-?\d+)\}',source))
extracted=Counter(re.findall(mant+r'\s*×\s*10(-?\d+)',raw.replace('−','-')))
assert intended==extracted,(intended-extracted,extracted-intended)
print('scientific notation',sum(intended.values()))
# Check each reference's displayed numbers against the bibliography, ignoring links.
pieces=re.split(r'(?m)^\[\d+\] ',re.sub(r'\f\d+\n','\n',bib))[1:]
entries=re.split(r'\\bibitem\{[^}]+\}',bbl)[1:]
assert len(entries)==len(pieces)==41
for part,entry in zip(pieces,entries):
    shown=re.sub(r'\\href\{[^}]+\}', '',entry)
    assert nums(shown)==nums(part),(nums(shown),nums(part))
print('bibliography entries',len(entries))
# Cross-check every occurrence in a bracketed citation against the label range.
for part in re.findall(r'\[([0-9 ,\n–-]+)\]',raw[:refstart]):
    if part in ("0,7","0,1","0,4"):continue
    assert all(1<=int(i)<=41 for i in nums(part)),part
# Verify the rendering of the posterior median and one MD likelihood.
for x in ['2.311628','13.14526','0.00379002','0.0597232','1.2922','5.78767']:
    assert x in raw and x in source

marks={}
for name in ['thermal','budget','witness','primary','rank','posterior','stress']:
    rows=Path('tables/'+name+'.tex').read_text().splitlines()
    offset=0
    for j,row in enumerate(rows):
        needle=signed(row)
        found=False
        for m in re.finditer(r'[^\n\f]+',raw[:refstart]):
            if m.start()>=offset and signed(m[0])==needle:
                for t in num.finditer(m[0]):
                    marks[m.start()+t.start()]=name+' row '+str(j+1)
                offset=m.end()
                found=True
                break
        assert found,(name,j,needle)
print('regenerated table fields',len(marks))
# A number may be a page, reference label, subscript, exponent or equation number.
# Poppler flattens positive powers and a few juxtaposed math symbols.
flat='100 101 102 103 104 105 106 107 108 109 1010 1012 1018 1022 215 218 219'.split()
intdoc='50 60 64 85 90 95 96 100 108 114 120 150 160 166 192 200 211 216 224 240 250 256 320 365 384 480 512 768 801 900 1018 1024 1455 2026 2054 4000 5990 8193 10000 65536 86400 604720 620000 4194304 21844115 2502630 2600217'.split()
assert len(obj('arb_reference'))==211 and len(table('evidence'))==166 and len(table('rank'))==108
assert 16*2**18==4194304 and 18*12==216 and 5*2*12==120 and 2**11+6==2054
assert 6+12*9==114 and round(e['relax_mix_dr']['hd14']['ESS'])==5990
assert ball('attenuated')>1018 and ball('low')<604720 and 'thermal cells 1455' in ip
assert '4.37.1' in receipt('lean') and receipt('lean').count('REJECTED ')==18
assert '4.37.1' in raw and '2.0.0' in raw
def surrounding(m):return raw[max(0,m.start()-22):m.end()+24].replace('\n',' ').replace('\f',' ')
def classify(m):
    pos=m.start()
    k=m[0]
    if pos in marks:return 'generated table',marks[pos]
    if raw[pos-1:pos]=='\f':return 'page',k
    if pos>=refstart:
        if k in nums(bbl) or k in ['32','33'] or int(float(k))<=41:return 'bibliography',k
        return None
    if re.search(r'\([IVXA-B]+\.$',raw[:pos]) and raw[m.end():m.end()+1]==')':return 'equation',k
    if raw[pos-1:pos]=='−' and '-'+k in reference:return 'value',reference['-'+k]
    if k in reference:return 'value',reference[k]
    if '.' in k:return None
    if k in flat and k not in ['100','108','1018']:return 'flattened power',k
    if int(k)<=41:
        if k in nums(source):return 'integer in specification or index',k
        if k in nums(bbl):return 'reference number',k
        if 1<=int(k)<=41:return 'reference or figure label',k
    if k in intdoc:return 'declared integer or count',k
    return None
counts=Counter()
issues=[]
ledger=[]
for i,m in enumerate(num.finditer(raw),1):
    a=classify(m)
    if a is None:
        issues.append((i,m[0],surrounding(m)))
        continue
    counts[a[0]]+=1
    ledger.append((i,1+raw.count('\f',0,m.start()),m[0],*a))
for t in issues:print('unresolved',t)
print(dict(counts))
print('tokens',len(ledger),'of',len(nums(raw)))
if issues:raise SystemExit(1)
with open('numbers.tsv','w',encoding='utf-8') as fp:
    for row in [('index','page','token','class','basis')]+ledger:print(*row,sep='\t',file=fp)
file=Path('receipts/numbers.tsv')
if file.exists():assert file.read_bytes()==Path('numbers.tsv').read_bytes()
print('PASS')

