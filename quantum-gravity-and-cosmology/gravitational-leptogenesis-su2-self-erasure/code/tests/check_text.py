"""Verify pdftotext -raw output, using separate evidence for numerical and structural tokens."""
from pathlib import Path
from decimal import Decimal as D, getcontext
from collections import Counter
import re,sys,hashlib
if not __debug__: raise RuntimeError("Enable assertions")
getcontext().prec=100
sys.path.insert(0,"src")
from verify import nums
raw=Path(sys.argv[1]).read_text()
tex=Path(sys.argv[2]).read_text()
bib=Path(sys.argv[3]).read_text()
pages=raw.split('\f')
if not pages[-1].strip(): pages.pop()
assert len(pages)==32
for i,p in enumerate(pages[1:],2):
    assert re.match(str(i)+r'\s',p), (i,p[:20])
assert '??' not in raw
token=r'\d+(?:\.\d+)?'
basis=Path('results/arm64')
bounds=(basis/'bounds-512.txt').read_text()
cts=Path('logs/constants.log').read_text()
def balls(s):return [next(nums(t)) for t in re.findall(r'\[[^]]+\]',s)]
def row(s,prefix):return next(l for l in s.splitlines() if l.startswith(prefix))
def constant(k):return balls(row(bounds,k+' '))[0]
def independent(k,i=0):return balls(row(cts,k))[i]
def point(v):return (D(v),D(v))
def times(pair,f):return tuple(sorted(z*D(f) for z in pair))
def blocks(task):return (basis/(task+'-512.txt')).read_text().split('PASS')[:2]
def rows(block):return [list(nums(l)) for l in block.splitlines() if l.startswith(('[','0','1'))]
def field(block,key):
    return next(nums(re.search(r'\b'+key+r' (\[[^]]+\])',block)[1]))
def datum(task,sign,time,col):
    return next(r[col] for r in rows(blocks(task)[sign]) if abs(r[0][0]-D(time))<D('1e-12'))
def value(pair):
    return sum(pair)/2
reg={}
def record(s,pair,src,rule='nearest'):
    v=D(s)
    unit=D(1).scaleb(v.as_tuple().exponent)
    lo,hi=pair
    if rule=='nearest':ok=max(abs(lo-v),abs(hi-v))<=unit/2
    elif rule=='upper':ok=hi<v
    elif rule=='lower':ok=v<lo
    else: raise ValueError(rule)
    assert ok,(s,src,lo,hi,rule)
    reg.setdefault(s,[]).append(src+' '+rule)
for k,s in [('H','4.70383786e13'),('T','5.78626310e15'),('r','2.27608040e-14'),
 ('C','3.21883424e-12'),('Cf','3.79543368e-53'),('Cd','6.80556256e-20'),
 ('GKS14_at_1e7','1.18327814e7'),('GKS16_at_1e4','4.770317e7'),
 ('GKS16_from_printed_14','40.3144'),('response_11.69','-2.694694971652743'),
 ('Y_at_11.69','1.83389152e-19'),('Y_at_11.69','1.8e-19'),
 ('smooth_scale_orders','42.3603'),('window_bounded_orders','38.7162')]:
    record(s,constant(k),'bounds '+k)
record('1.1833e6',times(constant('GKS14_at_1e7'),'.1'),'amplitude / 10')
record('5.07065904e-17',independent('GKS12 eta'),'constants GKS12')
record('1.1644881984',independent('hat factor'),'constants hat')
for k,s in [('smax_cells','1.058588'),('fmax_cells','0.793364'),
 ('weight_height_upper','88.313'),('tail_osc','1.785e-6'),('sup_upper','2.697070'),
 ('pos_upper','2.557798'),('neg_upper','2.581694'),('Y_at_11.69','1.83390e-19'),
 ('single_Y_upper','1.836e-19'),('one_sign_Y_upper','1.757e-19'),
 ('arbitrary_sign_Y_upper','3.498e-19')]: record(s,constant(k),'bounds '+k,'upper')
for k,s in [('hazard158','7.76e6'),('Y_at_11.69','1.83389e-19'),
 ('arbitrary_sign_Y_lower_opt','3.377e-19')]:record(s,constant(k),'bounds '+k,'lower')
for k,s in zip(row(cts,'57344').split()[-2:],('1.058558','0.793320')):
    record(s,point(k),'constants dyadic cover','upper')
record('1.402',independent('bootstrap growth'),'constants growth','upper')
for i,s in enumerate(['1.835510e-19','1.749146e-19','3.479731e-19','3.388704e-19']):
    record(s,independent('single, one sign',i),'constants Bessel '+str(i),'lower' if i==3 else 'upper')
for i,s in enumerate(['361.64144','8.23125e-12','1.772e-39']):
    record(s,independent('finite band',i),'constants finite '+str(i),'upper' if i==2 else 'nearest')
for k,a,b,g in [
 ('improved_rough','1.772e-39','1.248e-38','28.6911165'),
 ('TVone','3.014e-53','2.122e-52','42.4604373'),
 ('TVtwo','6.028e-53','4.244e-52','42.1594073'),
 ('unimodal','4.912e-53','3.458e-52','42.2483236'),
 ('window_unit_line','5.323e-51','3.748e-50','40.2133834'),
 ('window_bounded','1.673e-49','1.178e-48','38.7162309')]:
    y=constant(k+'_Y')
    record(a,y,k+' entropy','upper')
    record(b,times(y,'7.04'),k+' photon','upper')
    record(g,constant(k+'_orders'),k+' gap')
for k,j,y,e,g in [
 ('helical -8','1.735015e-10','6.290e-57','4.428e-56','46.1409'),
 ('helical 8','4.947549e-8','1.794e-54','1.263e-53','43.6858'),
 ('decay -8','3.540991e-10','7.524e-57','5.297e-56','46.0631'),
 ('decay 8','1.014880e-7','2.157e-54','1.519e-53','43.6058'),
 ('large -8','1.736510e-4','6.293e-51','4.430e-50','40.1407'),
 ('large 8','0.04937371','1.790e-48','1.260e-47','37.6867')]:
    for i,s in enumerate([j,y,e,g]):
        record(s,independent(k+' J',i),k+' '+['J','Y','eta','gap'][i],
               'upper' if i in (1,2) else 'nearest')
for k,s in [('rho_comoving','7.36299549e8'),('a_sph','3.95683404e15'),('entropy','4.58792417e14')]:
    record(s,field(blocks('decay')[1],k),'gradual '+k)
for t,a,h,g,b in [
 ('0','1','9.499','0','0'),('0.600','12.16','1.076','-1.4515','0'),
 ('0.640','27.36','0.564','36.701','0'),('0.675','139.83','0.225','-1.7847','0'),
 ('0.677','161.23','0.225','0.77854','0'),('0.685','272.46','0.280','-1.4289','0.6462'),
 ('0.700','507.39','0.518','-1.3328','0.999234'),('0.730','977.38','0.998','-0.90450','1'),
 ('0.800','2074.02','2.118','0.052058','1')]:
    label='decay +8 at '+t
    assert ' '.join([t,a,h,g,b]) in raw.replace('−','-')
    for s,col in zip([t,a,h,g,b],[0,1,3,5,10]):
        pair=datum('decay',1,t,col)
        record(s,times(pair,'1e11') if col==5 else pair,label+' col '+str(col))
for i in [0,1]:
    record('0.99923447',datum('decay',i,'.700',10),'heat '+str(i),'lower')
    record(('9.5','19')[i],datum('modes',i,'0',2),'initial ratio '+str(i))
    for k,t,vals in [(3,'.679',['1.2504e-11','8.3778e-12']),(4,'.679',['1.2982e-10','1.3971e-10']),
                     (5,'.679',['-1.05497','3.24108']),(5,'1.5',['0.0024711','0.0054583'])]:
        record(vals[i],datum('modes',i,t,k),'linear '+str(i)+' '+t+' col '+str(k))
    m=blocks('modes')[i]
    record(['350.60122','20.57914'][i],field(m,'sum_amplitude_sq'),'linear sum '+str(i))
    record(['1.119e-49','4.201e-49'][i],field(m,'eta_per_dlnk_bound'),'linear photon '+str(i),'upper')
for family,s in [('helical','4e-29'),('decay','2e-33'),('large','2e-33'),('modes','4e-27')]:
    mx=max(pair[1] for p in Path('results').glob('*/'+family+'-*.txt')
           for pair in [field(l,'max_abs_defect') for l in p.read_text().splitlines() if l.startswith('steps ')])
    record(s,point(mx),family+' defect','upper')
diag=Path('logs/evolve.log').read_text().splitlines()
for s,tag,j in [('4.47e-10','errors a G',-4),('1.34e-8','errors a G',-1),('1.91e-13','errors a P+',-1)]:
    record(s,point(max(D(l.split()[j]) for l in diag if tag in l)),'evolution diagnostic','upper')
for group,items in [
 ('benchmark inputs in bounds.cpp','8.7e-11 2.435323e18 2.10e-9 0.036 106.75 131.7 410.7 2.99792458e10 6e-10 2.588e-48 0.858 1.6e13 7.04 1.21 11.69'),
 ('units and exact model conversions','4.107e8 6e-4 4e-6 1.294 1.588'),
 ('rate references and temperature window','2.3 0.3328 103.4'),
 ('kernel and mesh parameters','0.5 0.794 0.010 0.040 0.200 0.001 12.5'),
 ('metric parameters and junctions','4.2 0.679 0.750 1.5'),
 ('continuation inequalities','0.05 0.078 0.08 0.16 0.92 0.98 1.001 1.08 0.002 0.003'),
 ('tests/negative.sh','141.7 0.790 0.658'),
 ('cited equation or section','4.10 4.12 4.15 4.3 4.4 4.6 4.9 6.3 6.7')]:
    for item in items.split():reg.setdefault(item,[]).append(group)
assert D('410.7')*10**6==D('4.107e8')
assert D(60)*D('1e-5')==D('6e-4')
assert D('.794')*2==D('1.588') and D('.794')+D('.5')==D('1.294')
mesh=Path('logs/mesh.log').read_text()
counts=[int(a) for a in re.findall(r'intersection in (\d+) fields',mesh)]
assert counts==[370,502,370,216] and sum(counts)==1458
assert sum(Path('logs/'+h+'.log').read_text().count('byte match ') for h in ['arm64','x86a','x86b'])==27
lean=Path('logs/lean.log').read_text()
assert lean.count('rejected ' )==8 and lean.split('base PASS')[0].count('depends on axioms')==16
assert Path('logs/portable.log').read_text().count('conversion mismatch')==3
# Exact numeric rendering of all scientific notation, including superscripts
# concatenated with 10 in the text layer. Use the complete exponent in each test.
def scientific(m):
    return m[1]+ 'e'+str(int(m[2].replace('−','-')))
sci=r'(\d+(?:\.\d+)?)\s*×\s*10([−-]?\d+)'
found=Counter(scientific(m) for m in re.finditer(sci,raw))
expected=Counter(a+'e'+str(int(b)) for a,b in re.findall(r'\\e\{([\d.]+)\}\{(-?\d+)\}',tex))
expected['4e-6']+=1
assert found==expected,(found-expected,expected-found)
# Guard the sign, pitch, seed and association of values to individual histories.
canonical=re.sub(sci,scientific,raw).replace('−','-')
for line in [
    "Sudden 10-6 -8 1.735015e-10 6.290e-57 4.428e-56 46.1409",
    "Sudden 10-6 +8 4.947549e-8 1.794e-54 1.263e-53 43.6858",
    "Gradual 10-6 -8 3.540991e-10 7.524e-57 5.297e-56 46.0631",
    "Gradual 10-6 +8 1.014880e-7 2.157e-54 1.519e-53 43.6058",
    "Sudden 10-3 -8 1.736510e-4 6.293e-51 4.430e-50 40.1407",
    "Sudden 10-3 +8 0.04937371 1.790e-48 1.260e-47 37.6867",
    "1.772e-39 1.248e-38 28.6911165",
    "3.014e-53 2.122e-52 42.4604373",
    "6.028e-53 4.244e-52 42.1594073",
    "4.912e-53 3.458e-52 42.2483236",
    "5.323e-51 3.748e-50 40.2133834",
    "1.673e-49 1.178e-48 38.7162309",
    "-1.05497 3.24108", "0.0024711 0.0054583", "350.60122 20.57914",
    "1.119e-49 4.201e-49", "-2.694694971652743",
    "Sudden, small 42/8 48/11 370", "Gradual 50/10 54/13 502",
    "Sudden, large 46/9 50/12 370", "16 42/8 48/11", "32 46/9 52/12 216"]:
    assert line in canonical,line
for key in found:assert key in reg,key
ids=re.findall(r'arXiv:((?:[a-z-]+/)?[\d]+(?:\.\d+)?(?:v\d+)?)',bib)
assert len(ids)==28 and all('arXiv:'+key in raw for key in ids)
mathnums=set(re.findall(token,tex))
reference=set(re.findall(token,bib))
versions={'3.0.1','3.6.0','4.37.1'}
struct={'0','1','2','3','4','5','6','7','8','9','10','11','12','13','14','15','16','17','18',
'19','20','21','22','23','24','25','26','27','28','29','30','31','32'}
joined={'101','102','103','104','106','107','108','1010','1011','1013','1014','1015','1018','1594'}
proof={'1458','370','502','216','374','506','212','57344','20224','5060','256','384','512'}
used=set()
out=['page\tline\tindex\ttoken\tevidence']
ct=Counter()
for page,p in enumerate(pages,1):
    tagged={}
    def mark(m,label):
        for tok in re.finditer(token,m[0]):tagged.setdefault(m.start()+tok.start(),label)
    for m in re.finditer(sci,p):
        key=scientific(m)
        mark(m,key+' '+', '.join(reg[key]))
        used.add(key)
    for m in re.finditer(r'arXiv:((?:[a-z-]+/)?[\d]+(?:\.\d+)?(?:v\d+)?)',p):
        assert m[1] in ids
        mark(m,'bibliography '+m[1])
    for m in re.finditer(r'\d+\.\d+\.\d+',p):
        assert m[0] in versions
        mark(m,'software '+m[0])
    for m in re.finditer(r'\([IVX]+\.\d+\)',p):mark(m,'numbered display '+m[0])
    for m in re.finditer(r'\[\d+(?:,\s*\d+)*\]',p):
        if all(1<=int(k)<=len(ids) for k in re.findall(token,m[0])):mark(m,'reference label '+m[0].replace('\n',' '))
    for tok in re.finditer(token,p):
        k=tok[0]; i=tok.start()
        line=p.count('\n',0,i)+1
        signed=('-' if i>0 and p[i-1]=='−' else '')+k
        if i==0 and page>1:ev='page number'
        elif i in tagged:ev=tagged[i]
        elif k in proof:ev='run or mesh count'
        elif '.' in k:
            key=signed if signed in reg else k
            assert key in reg,(page,line,signed)
            ev=', '.join(reg[key])
            used.add(key)
        elif k in joined:ev='base and power joined in extraction'
        elif k in mathnums:ev='integer in analytic source or cited equation'
        elif k in reference:ev='bibliographic integer'
        elif k in struct:ev='document numbering'
        else: raise AssertionError((page,line,k))
        out.append(f'{page}\t{line}\t{len(out)}\t{k}\t{ev}')
        ct[ev]+=1
missing=[k for k in reg if ('.' in k or 'e' in k) and k not in used]
assert not missing,missing
n=len(out)-1
assert n==len(re.findall(token,raw))
body='\n'.join(out)+'\n'
ledger=Path('results/numbers.tsv')
assert ledger.read_text()==body,"Token ledger differs from release"
print('Numeric tokens',n,'of',n,'assigned, missing 0')
print('Scientific expressions',sum(found.values()),'including all printed exponents')
print('References',len(ids),'pages',len(pages))
print('Ledger SHA256',hashlib.sha256(body.encode()).hexdigest())
