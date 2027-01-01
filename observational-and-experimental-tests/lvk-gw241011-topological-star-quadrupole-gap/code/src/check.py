"""Verify derived files against the reference evidence and numerical identities."""
from pathlib import Path
import csv,sys,math,xml.etree.ElementTree as ET
from fractions import Fraction as R
from guard import verify, reference
e=Path(sys.argv[1])
reference()
if e.resolve() != Path('evidence').resolve():
    verify(e, 'data')
def read(f):return (e/f).read_text()
def rows(f):return list(csv.DictReader(open(e/(f+'.tsv')),delimiter='\t'))
a=rows('events')
if not (len(a)==34): raise ValueError('src/check.py verification failed at original line 9')
for k in ['GWTC3','Phenom','EOB']:
    s=[v for v in a if v['analysis']==k]
    if not (len(set(v['member'] for v in s))=={'GWTC3':13,'Phenom':15,'EOB':6}[k]): raise ValueError('src/check.py verification failed at original line 12')
    for v in s:
        p=R(v['tail_fraction_exact'])
        if not (float(p)==float(v['tail']) and 0<p<1): raise ValueError('src/check.py verification failed at original line 15')
        if not (abs(float(p/(1-p)*R(501,499))-float(v['branch_vs_rest']))<1e-10): raise ValueError('src/check.py verification failed at original line 16')
    print(k,'min,max tail',min(float(v['tail']) for v in s),max(float(v['tail']) for v in s))
    r=[v for v in rows('common') if v['analysis']==k]
    if not (len(r)==5): raise ValueError('src/check.py verification failed at original line 19')
    if not (max(abs(float(r[2][q])-float(r[3][q])) for q in ['tail','x05_flat_x','x95_flat_D'])<.0001): raise ValueError('src/check.py verification failed at original line 20')
    for v in r:
        if not (abs(float(v['B_Kerr_vs_full'])*.499/float(v['tail'])-float(v['B_Kerr_vs_branch']))<1e-10): raise ValueError('src/check.py verification failed at original line 22')
        if not (float(v['B_Kerr_vs_flat_x'])<1<float(v['B_Kerr_vs_branch'])): raise ValueError('src/check.py verification failed at original line 23')
for r in rows('population'):
    if not (float(r['tail'])==int(r['below_m1'])/int(r['N'])): raise ValueError('src/check.py verification failed at original line 25')
if not ('GW241011 PASS' in read('highspin.log')): raise ValueError('src/check.py verification failed at original line 26')
if not ('tail both 0 6827' in read('highspin.log')): raise ValueError('src/check.py verification failed at original line 27')
hist=[list(map(int,l.split())) for l in read('hist.tsv').splitlines()]
if not (sum(map(sum,hist))==6827 and sum(map(sum,hist[:40]))==212): raise ValueError('src/check.py verification failed at original line 29')
if not (sum(sum(row[:50]) for row in hist[:40])==0): raise ValueError('src/check.py verification failed at original line 30')
ET.parse(e/'diagnostic.svg')
for j in rows('rational_fisher'):
    a,b,c=map(R,[j['J11'],j['J12'],j['J22']])
    if not (a>0 and a*c>b*b): raise ValueError('src/check.py verification failed at original line 34')
    r,=[r for r in rows('fisher') if r['det']+'_'+r['variant']==j['case'] and r['chi1']=='0.2']
    sd=math.sqrt(float(c/(a*c-b*b)))
    sh=math.sqrt(float(a/(a*c-b*b)))
    d=min(R(-1),b/a)
    z=math.sqrt(float(a*d*d-2*b*d+c))
    for k,t in [('sigmaD',sd),('sigmaH',sh),('zJointMin',z)]:
        if not (math.isclose(t,float(r[k]),rel_tol=1e-10)): raise ValueError('src/check.py verification failed at original line 41')
    print(j['case'],'rational projected precision verified')
for k in ['mesh','step']:
    dif=[]
    for r in rows('fisher'):
        if r['variant']!=k:continue
        row,=[v for v in rows('fisher') if v['variant']=='base' and v['det']==r['det'] and r['chi1']==v['chi1']]
        for key in ['sigmaD','sigmaH','zJointMin']:
            if math.isfinite(float(r[key])):dif.append(abs(float(r[key])/float(row[key])-1))
    print(k,'max relative change',max(dif))
    if not (max(dif)<.01): raise ValueError('src/check.py verification failed at original line 51')
if not (len(rows('sources'))==28): raise ValueError('src/check.py verification failed at original line 52')
if not ('PASS 1023' in read('exact.log')): raise ValueError('src/check.py verification failed at original line 53')
if e.resolve() == Path('evidence').resolve():
    s=read('lean.log')
    if not (s.count('REJECT mutant_')==20 and s.count('⊢ False')==20): raise ValueError('src/check.py verification failed at original line 56')
    if not ('sorryAx' not in s and s.count('depends on axioms: [propext, Classical.choice, Quot.sound]')==79): raise ValueError('src/check.py verification failed at original line 57')
    for k in ['arb-original','arb-first','arb-second']:
        s=read(k+'.log')
        for bits in (256,512):
            if not ('PASS 8036 checks at '+str(bits) in s): raise ValueError('src/check.py verification failed at original line 60')
    print('Lean and three Arb logs checked')
print('PASS independent output checks')
isolated=Path('evidence/lean-isolated.log').read_text()
names=[l.split('|')[0] for l in Path('src/mutants.txt').read_text().splitlines()]
if len(set(names)) != 20 or len(names) != 20: raise ValueError('test register')
for label in names:
    name='reject_'+label
    if isolated.count('REJECT All '+name+' ') != 1 or isolated.count('REJECT '+name+' '+name+' 3\n') != 1:
        raise ValueError(label)
if isolated.count('⊢ False') != 40: raise ValueError('counterclaims')
records=rows('sources')
if sum(r['status']=='immutable payload' for r in records)!=25 or sum(r['status'].startswith('historical snapshot') for r in records)!=3: raise ValueError('input coverage')
if len(rows('fisher'))!=51 or len(rows('rational_fisher'))!=3 or len(rows('slice'))!=30: raise ValueError('design or slice coverage')
print('PASS 79 axiom reports, 20 collective and 20 individual rejections, 25 immutable pins and 3 historical snapshots')
