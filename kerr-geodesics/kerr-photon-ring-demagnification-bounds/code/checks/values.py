"""Check the article's signed decimal rows, indexed by manuscript.tex line."""
from decimal import Decimal as D,getcontext,ROUND_DOWN
from pathlib import Path
import csv,re
if not __debug__:raise RuntimeError('Assertions required')
getcontext().prec=380
def table(n):
    return csv.DictReader(open('data/'+n+'.tsv'),delimiter='\t')
bounds={r['quantity']:(D(r['lower']),D(r['upper'])) for r in table('bounds')}
data={int(r['line']):r['signed_tokens'].split() for r in table('printed')}
original=sum(map(len,data.values()))
log=Path('evidence/replay.log').read_text()
def take(n):
    return data[n].pop(0)
def given(n,expected):
    token=take(n)
    assert token==expected,(n,token,expected)
def pair(k):
    if isinstance(k,str):return bounds[k]
    if isinstance(k,tuple):return k
    return (k,k)
def test(n,key,factor=1,prefix=False):
    val=D(take(n))
    grid=D(1).scaleb(val.as_tuple().exponent)
    for x in pair(key):
        x=x*D(factor)
        if prefix:assert x.quantize(grid,rounding=ROUND_DOWN)==val,(n,key,x,val)
        else:assert abs(val-x)<grid/2,(n,key,x,val)
def interval(n,key,f=1):
    a,b=pair(key)
    l,u=D(take(n)),D(take(n))
    assert l<=a*f<=b*f<=u,(n,key,l,a*f,b*f,u)
def diff(a,b):
    l,r=pair(a); x,y=pair(b)
    return l-y,r-x
def pre(n,k):test(n,k,prefix=True)
# Inputs, conventions, seeds, literature, and implementation constants.
for n,s in {73:'0.9999',107:'6.3',265:'0.99999',267:'0.998',552:'2.8 0.15 1.75',
 615:'2.16 2.40 2.45 2.60',685:'2.16 2.376',686:'2.40 2.648',690:'2.16 2.40',
 694:'2.648 2.648 2.16 2.376 2.40 2.648',733:'-0.01 0.17 -0.08 0.09 -0.09 -0.04 0.09 -0.10',
 749:'0.1',765:'0.1 0.55',855:'1.89 1.49',988:'3.6.0 3.0.1',998:'0.995',1002:'4.37.1'}.items():
    for item in s.split():given(n,item)
for n,key in [(73,'bound/gamma'),(245,'bound/r'),(246,'bound/gamma'),(249,'bound/gamma'),
 (280,'bound/polarR'),(281,'bound/polarGamma'),(341,'bound/polarD'),
 (354,'sky/9999/90/horizontal'),(355,'sky/9999/90/asym'),(503,'twin/l'),(504,'twin/h'),(505,'twin/r'),
 (558,'target/d'),(559,'model/Kerr/g'),(560,'model/Kerr/w'),(590,'twin/KerrDelta'),
 (590,'twin/KerrTau'),(590,'twin/staticTau'),(730,'target/delta'),
 (762,'minimax/Hayward/Gp'),(763,'minimax/Hayward/Wp')]:pre(n,key)
pre(498,(D(2187)/3700).sqrt())
pre(265,D(re.search('cap-free bound at 0.99999, gamma ([0-9.]+)',log)[1]))
angle=diff('twin/KerrDelta','twin/staticDelta')
delay=diff('twin/staticTau','twin/KerrTau')
for n in [73,585]:test(n,angle)
for n in [73,588]:test(n,delay)
test(359,'sky/9999/17/asym',100)
assert D(take(359))>pair('sky/9999/17/resHi')[1]*10**6
moves=re.findall(r'move/rho <= (\S+) L <= (\S+)',log)
assert len(moves)==3
for i,e in enumerate([-23,-142]):
    assert max(D(x[i]) for x in moves)<D(take(552))*D(10)**e
for n in (571,576):
    for k in ('g','w'):test(n,'model/Kerr/'+k)
for i,m in enumerate(['RN','Hayward','Bardeen','IE']):
    for k in ['param','g','w','dg','dw']:
        test(572+i,'model/'+m+'/'+k,100 if k in ['dg','dw'] else 1)
    for k in ['spin','scale']:test(716+i,'free/'+m+'/'+k)
    test(716+i,'end/'+m+'/delta',100)
    for e in ['G','W']:test(774+i,'minimax/'+m+'/'+e,100)
    for a in ['17','30']:
        for e in ['G','W']:test(774+i,'fixed/'+a+'/'+m+'/sigma'+e,100)
for i,m in enumerate(['Schw','Kerr','RN','Hayward','Bardeen','IE','Twin']):
    for k in (['ratio','sigma'] if i>=2 else ['ratio']):
        for j in ('0','1'):test(655+i,'finite/'+m+'/'+j+'/'+k,100 if k=='sigma' else 1)
test(666,'model/Schw/w')
for i in [0,1]:
    test(666,'finite/Twin/'+str(i)+'/shift',100)
    interval(676+i,'finite/Kerr/0/W'+str(i+1))
    for j in [1,2]: interval(685+i,'witness/'+str(i)+'/error'+str(j),10**5)
test(731,'target/delta',100)
for n,s in enumerate(['-0.18 0.16 3.62','-0.17 0.01 5.125','-0.14 0.05 4.92'],742):
    for t in s.split():given(n,t)
    test(n,'target/d',s.split()[-1])
for a in ('17','30'):
    base='fixed/'+a+'/RN/'
    top=pair(base+'g'); g=pair('model/Kerr/g');an=pair(base+'A')
    for candidate in [(1-top[1]/g[0],1-top[0]/g[1]),tuple(v.exp()-1 for v in diff(g,top))]:
        test(778,tuple(max(x,y)/3 for x,y in zip(an,candidate)),100)
for k in ('spin','A'):
    for a in ('17','30'):test(783,'fixed/'+a+'/RN/'+k)
test(785,angle,D(1)/3)
for k in ('Delta','Tau'):test(785,'twin/sigma'+k,100)
for n,(spin,deg,exp) in enumerate([(9900,17,6),(9999,17,6),(9999,30,5),(9999,50,3),(9999,90,3)],833):
    test(n,D(spin)/10000)
    base=f'sky/{spin}/{deg}/'
    for k in ['horizontal','vertical','asym']:test(n,base+k,100 if k=='asym' else 1)
    interval(n,(pair(base+'resLo')[0],pair(base+'resHi')[1]),10**exp)
for a,e in [(17,6),(30,5)]:
    v=take(878)
    for name in ['darwin','linux-a','linux-b']:
        assert Path('evidence',name+'.log').read_text().count(f'continuous spin checked {a} peak bound {v}e-0{e}')==2
test(880,'continuum/17/bound',10**6)
for i,op in enumerate(['Cubic','Quartic','EdGB']):
    for j in [0,1]: interval(951+i,'linear/'+op+'/finite'+str(j))
assert not any(data.values()),{k:v for k,v in data.items() if v}
print('PASS',original,'body decimal or version tokens accounted for')
