"""Check the typeset digit ledger, printed bounds and optional PDF extraction."""
from collections import Counter
import csv, re, sys, subprocess
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
if not __debug__:
    raise RuntimeError('Assertions required')
here = Path(__file__).resolve().parent
root = here.parent
token = re.compile(r'[0-9]+(?:\.[0-9]+)?|\.[0-9]+')
def digits(s):
    return re.findall('[0-9]',s)
with (here/'occurrences.tsv').open() as f:
    rows = list(csv.DictReader(f,delimiter='\t'))
pages = {p:[] for p in range(1,36)}
ids = []
counts = Counter()
for row in rows:
    p,j,c = [int(row[a]) for a in ('page','line','column')]
    x,origin = row['token'],row['origin']
    assert token.fullmatch(x)
    pages[p].append((j,c,x))
    counts[origin.split('.')[0]]+=1
    if origin.startswith(('tex.','bbl.')):
        src = origin.split(',')
        assert len(src)==len(digits(x))
        ids.extend(src)
    if origin=='page':
        assert int(x)==p
    if origin=='reference':
        assert 1<=int(x)<=23
assert counts==dict(tex=2287,bbl=40,figure=45,page=34,reference=46,counter=23,heading=21,equation=81)
assert len(ids)==len(set(ids))==4124
assert len(rows)==2577 and sum(len(digits(r['token'])) for r in rows)==4455
assert Counter(int(r['token']) for r in rows if r['origin']=='reference')==Counter({n:2 for n in range(1,24)})
if len(sys.argv)>1:
    for mode in [[],['-layout'],['-raw']]:
        pdf=subprocess.check_output(['pdftotext',*mode,sys.argv[1],'-']).decode('utf-8')
        pp=pdf.split('\f')
        assert len(pp)==36 and not pp[-1].strip()
        for p,s in enumerate(pp[:-1],1):
            values = [x for j,c,x in pages[p]]
            assert Counter(digits(s))==Counter(digits(''.join(values))),p
            if mode!=['-raw']:
                assert Counter(token.findall(s))==Counter(values),p
            if mode==['-layout']:
                observed=[(j,m.start()+1,m[0]) for j,line in enumerate(s.splitlines(),1) for m in token.finditer(line)]
                assert pages[p]==observed,p
    print('PASS default and layout token inventories and raw digit inventories on each page')

written={r['token'] for r in rows}
def printed(x):
    assert x.lstrip('-') in written,x
    return Q(x)
def inside(a,b,x,y):
    assert printed(a)<=x<=y<=printed(b),(a,b,x,y)
polar=(root/'polar/verification.log').read_text()
nodes=[line.split() for line in (root/'crosscheck/nodes.txt').read_text().splitlines()]
table=[('1.06672','1.10513',13),('1.37029','1.37186',15),('-8.182','7.405',19),
       ('-1.20009','-1.19852',15),('-1.13646','-1.09805',13)]
assert sum(int(r[3]) for r in nodes[:5])==printed('4401')
for (s,a,b,n),(l,h,k) in zip(nodes,table):
    printed(s)
    printed(n)
    inside(l,h,Q(int(a),10**(32-k)),Q(int(b),10**(32-k)))
for a,b,c,d in re.findall(r'F derivative \[(.*?),(.*?)\] T derivative \[(.*?),(.*?)\]',polar):
    assert printed(a)<printed(b)<0 and printed(c)<printed(d)<0
assert sum(printed(x) for x in ('6827309','10692031','3003169'))*10**32<printed('2.1')*10**39
assert sum(printed(x) for x in ('156','1173','5','31','557'))==printed('1922')
a,b=re.findall(r'^zero \[(.*?),(.*?)\]',polar,re.M)[-1]
inside('0.861969859524786588','0.861969859524786802',Q(a),Q(b))
center = printed(nodes[2][0])
l,h = map(lambda x:Q(int(x),10**32),nodes[2][1:3])
d = -printed('0.0073259774')
assert l<0<h
inside('0.861969859524786588','0.861969859524786802',center-l/d,center-h/d)
x=printed('0.861969859524787')
assert x-Q(5,10**16)==printed('0.8619698595247865')<Q(a)<Q(b)<printed('0.8619698595247875')==x+Q(5,10**16)
for a,b in re.findall(r'\[(-[\d.]+),(-[\d.]+)\]',next(l for l in polar.splitlines() if l.startswith('T at .87'))):
    assert printed(f'{float(a)*1e6:.6f}')==Q(a)*10**6
    assert printed(f'{float(b)*1e6:.6f}')==Q(b)*10**6
M=10**38
bl,bh=[-Q(int(z),10**32*M*M) for z in reversed(nodes[5][1:3])]
inside('1.95634794739046','1.95634794739129',bl*10**80,bh*10**80)
s=10**70
r=isqrt(19*s*s//100)
L,H=[2*M*(1-Q(k,s))/999 for k in (r+1,r)]
product=printed('250.98407')
lo,hi=16*L**2*bl,16*H**2*bh
assert printed('0.001001000989914960430')**2<=lo*product<=hi*product<=printed('0.001001000989915167743')**2<Q(1,999)**2
inside('250.98407555917','250.98407555928',1/(999**2*hi),1/(999**2*lo)+Q(1,10**68))
assert lo*printed('250.98408')>(Q(1,999)+251*bh)**2
q=printed('.00068417663936')
inside('117.250209302800910','117.250209302849477',q*q/hi,q*q/lo)
assert printed('117.2502')<q*q/hi<q*q/lo<printed('117.25021')
assert 400*bh*H*H<printed('.000315923136535')**2
a,b=re.search(r'gap in units 1e-82 \[(.*?),(.*?)\]',polar).groups()
inside('1.7357833467554','1.7358239825591',Q(a),Q(b))
assert '[1.234464721295795,1.234464721295799]' in polar
assert printed('64123.48')<Q('64123.4837483')<Q('64123.4837485')<Q('64123.485')
assert printed('204458.51')<Q('.004')*(1-Q('1e-5'))**2/(bh*10**72)
assert Q('.004')**2*(1-Q('1e-5'))**2/(4*H**2*bh)>printed('15000')
for machine in ('arm','x86a','x86b'):
    data=root/'crosscheck/evidence'
    balls=(data/f'intervals-{machine}.log').read_text()
    def bounds(name):
        pairs=re.findall('^'+re.escape(name)+r' \[(\S+) \+/- (\S+)\]',balls,re.M)
        assert len(pairs)==2,name
        return min(Q(a)-Q(b) for a,b in pairs),max(Q(a)+Q(b) for a,b in pairs)
    inside('0.04103872678484903347','0.04103872678484903348',*bounds('optimal uniform floor'))
    inside('.25000000558793566180','.25000000558793566181',*bounds('homogeneous cut'))
    assert bounds('bootstrap derivative')[1]<printed('0.310222')
    assert bounds('3H lower bound')[0]>printed('1.4815')
    assert bounds('D5 majorant')[1]<printed('2.052251')*10**39
    for name,value,k in [('species coefficient before division by C_star','0.0335717458084',0),
                        ('length multiplier divided by sqrt(C_star)','5.45774244238',0),
                        ('compact minimum time','0.250020836458891',0),('compact N curvature','3.13619614526826',37)]:
        a,b=bounds(name)
        assert printed(value)<=a*10**k<=b*10**k<printed(value)+Q(1,10**len(value.split('.')[1])),(machine,name)
    assert bounds('local N curvature upper')[1]<printed('6.34')*Q('1e-37')
    assert bounds('squeezed necessary product lower')[0]>printed('204458.51')
    log=(data/f'seed-{machine}.log').read_text()
    for x in ('0.0001538876512','0.0001077366247'):
        assert 'fine='+x in log
        printed(x)
    m=(data/f'modes-{machine}.log').read_text()
    values=[Q(x) for x in re.findall(r'(?:integral|sum|symmetric_slope)=(\S+)',m)]
    for i,v,e in [(1,'-5.44278935',5),(2,'5.44219945',5),(20,'1.37107514',15),(21,'-1.19930509',15),(24,'-.00734394350544',0)]:
        assert abs(printed(v)-values[i]*10**e)<Q(1,2*10**len(v.split('.')[1])),(machine,i,v,values[i])
print('PASS 2577 tokens, 4455 digits, 35 pages, printed bounds and diagnostics')
