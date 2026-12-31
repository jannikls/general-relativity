"""Verify numerical tables and classify all digit tokens in pdftotext -raw output.
Run from the root with the path to the text file as the sole argument.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
import re,sys
def require(ok,where):
    if not ok: raise ValueError(where)
def read(path): return Path(path).read_text(encoding="utf-8")
def numbers(s): return re.findall(r'[0-9]+(?:\.[0-9]+)*',s)
def signed(s): return re.findall(r'-?\d+(?:\.\d+)?',s)
def grid(x,n):
    k=round(x*10**n)
    return ('-' if k<0 else '')+str(abs(k)//10**n)+'.'+str(abs(k)%10**n).zfill(n)
def balls(t,kind):
    return [(k,Q(y)-Q(r),Q(y)+Q(r)) for k,y,r in
            re.findall(r'^'+kind+r' (\S+) \[([^ ]+) \+/- (\S+)\]$',t,re.M)]
t=read(sys.argv[1]).replace('−','-')
pages=t.rstrip('\f\n').split('\f')
for i,page in enumerate(pages[1:],2):
    require(page.strip().split()[0]==str(i),('page',i))
labels={k:v for k,v in re.findall(r'^MATCH (\S+) (\S+)$',read('certificates/rounding.txt'),re.M)}
require(len(labels)==79,'table size')
log=read('certificates/alpha-512.log')
for k,l,h in balls(log,'BALL'):
    require(labels[k]==grid(l,42)==grid(h,42),k)
# Reading order of the abstract, response table, third theorem, finite
# combinations, signed spectra, models and supplementary factors.
keys=['I.gv']+['observer.'+k for k in ['S4','ring','dipole','inclDipole','backRing','backInclDipole']]
keys+=['I.gv','I.g','I.v','I.gv','I.h']
fields=[x+'.'+f for x in 'SNC' for f in 'gvfh' if (x,f)!=('C','f')]
keys+=[k+'.'+q for k in fields for q in ['z0','zp','log']]
models=['G','GV','GV1','GV3','SM']
keys+=[m+'.'+s for m in models for s in ['S.log','N.log','ratio','Planck','observer']]
keys+=[a+'.'+b for a in ('ratio',) for b in 'gvfh']
keys+=['line.sphere','line.product','line.pref','line.alternative','observer.Boltzmann','observer.smeared','shell.minusSlope']
dec=re.findall(r'-?\d+\.\d{42}(?!\d)',t)
require(set(keys)==set(labels) and len(dec)==len(keys),'coverage')
for k,x in zip(keys,dec): require(x==labels[k],(k,x))
print('PASS signed 42-place occurrences',len(dec),'labels',len(set(keys)))
# Check rational heat coefficients and all table powers by direct lookup.
rows={k:z for k,z in re.findall(r'^EXACT (\S+) z0 (\S+)',log,re.M)}
require(len(rows)==11,'zero values')
for x in 'SNC':
    data=' '.join(rows[k] if k in rows else '—' for k in (x+'.'+f for f in 'gvfh'))
    require(x+' '+data in t,x)
p={(m,x):v for m,x,v in re.findall(r'^EXACT (\S+) ([NS]) combined p (\S+)',log,re.M)}
delta={m:(a,b) for m,a,b in re.findall(r'^EXACT (\S+) delta (\S+) p (\S+)',log,re.M)}
for m,w in zip(models,['(0,0,0)','(1,0,0)','(1,1,0)','(1,3,0)','(12,45,4)']):
    a,b=delta[m]
    require(' '.join([w,p[m,'N'],p[m,'S'],a,b]) in t,m)
    require(Q(p[m,'N'])-Q(p[m,'S'])==2+Q(a)/2==Q(b),m)
powers=[delta[m][1] for m in ['G','GV','GV3','SM']]
require(''.join(re.findall(r'\d+',t.split('magnitude ratio are\n')[-1].split('(IX.3)')[0]))==''.join(powers).replace('/',''),'powers')
increment=str(Q(powers[-1])-Q(powers[0]))
require(t.count(increment)==2 and '=\n'+increment.replace('/','\n')+'\n.' in t and increment=='91/120','increment')
print('PASS 11 zero values, 20 model fractions, four theorem powers and increment')
towerlines=['7/2 3/2 5/3 -125/12 1/3','7/2 5/2 -1 9/4 1/3',
            '5/2 1/2 1 -9/4 1/3','5/2 3/2 -1/3 1/12 1/3',
            '2 0 4/3 -4/3 1/3','3/2 1/2 1/3 -1/12 1/3',
            '2 1 2 -18 2/3','5/2 1/2 2 -9/2 2/3','1 0 1 0 2/3']
for row in towerlines: require(' '+row+'\n' in t,row)
# Every direct comparison must agree with the independent intervals.
printed=['3.72344','6.65246','-18.3118']
vw=[]
for machine in ['alpha','gamma']:
    terms=balls(read('certificates/cpp-'+machine+'.txt'),'VW')
    require(len(terms)==12,'VW terms')
    for i,(k,l,h) in enumerate(terms):
        value=grid(l,15)
        require(value==grid(h,15) and value+' '+printed[i%3] in t,(k,value))
        vw.append(value)
print('PASS nine polynomial towers and three literature comparisons')
# Combine all error components at the upper endpoints against the
# outward-rounded bounds in the paper. Values are parsed as fractions.
bounds=[]
for bits,heat,ring in [(256,'2.61e-50','7.54e-63'),(512,'2.39e-78','1.32e-91')]:
    for machine in ['alpha','beta','gamma']:
        lines=read('certificates/'+machine+'-'+str(bits)+'.log').splitlines()
        par=lines[1].split(' J ')[1]
        expect=par+' '+' '.join(s.replace('e',' ×10') for s in [heat,ring])
        require(expect in t,expect)
        count=0
        for line in lines:
            if not line.startswith('BOUND '):continue
            u=[Q(a)+Q(b) for a,b in re.findall(r'\[([^ ]+) \+/- (\S+)\]',line)]
            require(len(u)>=2 and sum(u[:2])<Q(ring if 'ring' in line else heat),line)
            count+=1
        require(count==5,'errors')
    bounds.extend(numbers(expect))
print('PASS heat and ring bounds at two precisions')
# Audit all bibliographic tokens in order, without page headers.
txt='\n'.join([pages[0]]+[page.strip().split('\n',1)[1] for page in pages[1:]])
bib=txt.split('[1] G. W. Gibbons,')[-1]
records=['138 141 1978','146 90 1978','170 480 1980','222 245 1983','219 251 1989',
 '54 6312 1996 9606052','57 2436 1998 9709224','582 313 2000 0003081',
 '14 022 2023 2203.06155','2412.14014 3','2511.01400 2','2504.00900','2504.00920 2',
 '08 2026 191 2605.03015 3','2511.06604','2610.31027','2601.01666','3 2601.23146',
 '78 065401 2026 2603.18068','2605.30423','2511.11873','2009.12464 2',
 '2012.06345','0 2505.11330 3','113 086006 2026 2506.02142','0 136 151601 2026 2603.20913','2506.07556']
require(['1']+numbers(bib)==sum(([str(i)]+s.split() for i,s in enumerate(records,1)),[]),'reference sequence')
print('PASS reference sequence',len(records))
# Every token is checked. For scalar integers in equations this is a
# provenance check against the derivations and code, not a proof of context.
origins={
'42-place':{x.lstrip('-') for x in dec},
'comparison':{x.lstrip('-') for x in printed+vw},
'error bounds':{x for x in bounds if '.' in x},
'versions':set('0.9.0 3.6.0 3.0.1 4.37.1'.split()),
'cited displays':set('4.13 4.17 6.4 2.31 2.34 2.24 2.28 2.38 2.39 2.40 5.26'.split()),
'publication metadata':set(numbers(' '.join(records)))-{str(i) for i in range(34)},
'structural or small integer':set(map(str,range(len(pages)+1))),
'certificate integer':set(numbers('\n'.join(x for x in log.splitlines() if x.startswith('EXACT ')))),
'verification':set('42 44 55 67 79 111 128 136 241 377 256 512'.split()),
'source lines and equations':set('34 37 40 51 60 79 98 699 708 1438 1445 1896 1918'.split()),
'analytic and spectral parameters':set(numbers(read('scripts/check.py')+read('src/volkov.py')+read('src/balls.py')+read('scripts/independent.cpp')+read('src/Certificate.lean')))|set(bounds)
}
counts=Counter()
for token in numbers(t):
    category=next((k for k,s in origins.items() if token in s),None)
    require(category is not None,('unclassified number',token))
    counts[category]+=1
print('Token categories',dict(counts))
print('PASS numeric tokens',sum(counts.values()),'of',len(numbers(t)),'pages',len(pages))
