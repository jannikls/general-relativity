"""Cross-check manuscript numerical tables and metadata against released data."""
from pathlib import Path
import re,csv,json
from decimal import Decimal as D,getcontext
getcontext().prec=90
read=lambda n: Path(n).read_text()
def rows(n,label):
    t=read(n+'.tex').split(r'\label{'+label+'}',1)[1].split(r'\midrule',1)[1].split(r'\bottomrule')[0]
    return [[x.strip().strip('$') for x in l.rstrip('\\').split('&')] for l in t.splitlines() if '&' in l]
def check(a,b):
    v=D(a)
    assert abs(v-D(b))<=D('0.5')*D(10)**v.as_tuple().exponent,(a,b)
def table(n):
    return list(csv.DictReader(open('code/numerics/'+n+'.csv')))
source=list(csv.DictReader(open('code/records/matches.csv')))
for p,h,r,b in rows('crossing','samples'):
    row=next(z for z in source if D(z['slope'])==D(p) and abs(D(z['height'])-D(h))<D('1e-10'))
    for t,col in [(h,'height'),(r,'radius'),(b,'beta')]:
        check(t,row[col])
        if t!=row[col]:
            u=D(row[col]);delta=D('0.5')*D(10)**u.as_tuple().exponent
            check(t,u+delta);check(t,u-delta)
for e,u,v in rows('shooting','drifttable'):
    for y,p in [(u,'-0.0364'),(v,'-0.06')]:
        check(y,next(z['height'] for z in table('scan') if z['slope']==p and z['offset']==e))
data=[json.loads(l) for l in read('code/numerics/integrators.jsonl').splitlines()]
for method,tol,x,*q in rows('shooting','replay'):
    z=next(z for z in data if z['method']==method and z['eps2']==.001 and z['g0']=='.0299' and z['rtol']==10**int(tol[4:-1]))
    check(x,str(z['rend'] if z['status'] else z['T_zeros'][0]))
    if z['status']:assert 'exhausted' in q[0]
    else:check(q[0],str(z['phi6']));check(q[1],str(z['dphi6']))
profile={D(x['r']):x for x in table('profile')}
for r,*v in rows('numerical','numerics'):
    for t,k in zip(v,'h p T S rate ratio'.split(),strict=True):check(t,profile[D(r)][k])
for heading in ['cubes','comparison']:
    assert len(rows('validation' if heading=='cubes' else 'regularity',heading))==(3 if heading=='cubes' else 2)
for v in ['8.7680','10.1774','1.5623','1.5724']:
    assert v in read('regularity.tex') and v in read('manuscript.tex') and v in read('code/verify_all.py')
for n in ('table','cross','checks','critical'):
    s=read(f'code/records/{n}-512.txt')
    for l in s.splitlines():
        if l.split()[0] in ('center','DSZ','root','phi','simple_S_zero','slope'):
            numbers=l.split()[1:]
            if l.startswith('root'):numbers=numbers[4:5]
            if l.startswith('center'):numbers=numbers[:2]
            if l.startswith(('simple','slope')):numbers=numbers[:1]
            for v in numbers:assert any(v in p.read_text() for p in Path('.').glob('*.tex')),v
urls=set(re.findall(r'\\href\{([^}]+)\}',read('manuscript.bbl')))
assert len(urls)==16
for ar,doi,*rest in json.loads(read('code/records/references.json')):
    assert {'https://doi.org/'+doi,'https://arxiv.org/abs/'+ar}<=urls
s=read('manuscript.tex').split(r'\begin{abstract}')[1].split(r'\end{abstract}')[0]
assert len(s.split())<=200
print('PASS decimal tables, principal enclosures and coordinates, eight verified DOI/arXiv pairs, abstract',len(s.split()),'words by whitespace')
