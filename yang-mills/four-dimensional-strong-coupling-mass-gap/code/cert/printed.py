"""Check the larger published numerical entries against the certificate data."""
import csv,json,re
from pathlib import Path
from fractions import Fraction as Q
from triality import table
from controls import powers
from collections import Counter
data=json.loads(Path('logs/bounds.json').read_text())
three,two=data['SU3'],data['SU2']
entries=list(csv.DictReader(Path('numerals.tsv').open(),delimiter='\t'))
source=Counter()
for row in entries:
    pieces=row['source_tokens'].split()
    assert ''.join(pieces)==row['pdf_token']
    source.update(pieces)
def printed(*xs):
    for x in xs:assert source[str(x)]>0,x
def decimal(n,places=12):
    a,b=divmod(n,10**places)
    return str(a)+'.'+str(b).zfill(places)
def upward(q,places):
    return decimal(-(-q*10**places//1),places)
for key in ('C','D','S','S0','J','small','Mrest','M','P'):
    printed(decimal(two['upper12'][key]))
for fixed in (1043074061095,1065243432584,125920613790,3344520949,1235620425,7801040011,4356245294):
    printed(decimal(fixed))
for q in map(Q,three['tail']):printed(upward(q,6))
for key in ('V','restricted'):printed(decimal(three[key],28))
printed(*three['edges'])
printed(*three['counts'])
B,x,N,P,H,q,ys=json.loads(Path('logs/frontier.json').read_text())
printed(*P,*H,q,*ys[1:3])
for v in ('ordinary','neutral','pairs'):
    for k,c in two[v].items():
        if v=='ordinary' and int(k)>10:continue
        printed(*str(c).split('/'))
printed(*two['obstruction'],*two['extended'])
for line in Path('logs/memory.log').read_text().splitlines():
    R=line.split()
    if R[0]=='loss_base':printed(R[2].split('=')[1])
    if R[0]=='loss' and (R[2]=='6' or R[1:3]==['36','7']):printed(R[-1])
    if R[0]=='step' and R[1]=='36':printed(decimal(int(R[4]),8))
for line in Path('logs/strands.log').read_text().splitlines():
    R=line.split()
    if R[0]=='torus' and R[3]=='132':printed(R[-1])
W=table(B,x)
for k in [(1,1,0),(2,0,0)]:printed(*W[k])
for n,endpoint,labels in [(2,'0.8232',[(1,0)]),(3,'1.150',[(1,0),(1,1),(2,0)])]:
    from controls import dim
    R,e=powers(n,Q(endpoint),64)
    for k in labels:
        d=dim(n,*k)
        lo=R[k]/(R[0,0]+e)/d
        hi=(R[k]+e/d)/R[0,0]/d
        a=lo*10**18//1
        assert hi*10**18<a+1
        printed(decimal(a,18))
assert Q('1.150')*Q('0.069907836865173467')<Q('.081')
assert Q('.8232')-Q('.81379')==Q('.00941')
assert Q('0.200225')*Q('1.03')>=Q('0.8232')/4
assert 5*Q('.20128')==Q('1.0064')
assert Q(4)*Q('1.03')<5
assert tuple(two['hexagons'][str(i)] for i in [7,8])==(384,96)
assert len([l for l in Path('lean/Certificate.lean').read_text().splitlines() if l.startswith('theorem ')])==41
print('Printed scalar tables, short coefficients, root numerators, loss data and tail ratios checked')
