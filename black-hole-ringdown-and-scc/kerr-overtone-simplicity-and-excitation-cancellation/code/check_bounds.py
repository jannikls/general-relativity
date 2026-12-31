"""Read back the displayed bounds and rounded values from the archived balls.
The complete proof is verify_all.py. Run this additional check from here."""
if not __debug__: raise RuntimeError("Run without -O")
import csv,json
from pathlib import Path
from flint import acb as C,arb as R,ctx
ctx.prec=220
I=C(0,1)
def read(name,header=False):
    with open(name+'.csv') as f:
        t=list(csv.reader(f))
    return t[int(header):]
def rounding(x,decimal):
    p=len(decimal.split('.')[1])
    assert abs(x-R(decimal))<R(1)/(2*10**p),(x,decimal)
def linear(z):return [z.real,z.imag]
def display(seq,vals):
    for x,v in zip(seq,vals.split(),strict=True):rounding(x,v)
paths=[read('path'+str(k)) for k in range(8)]
assert list(map(len,paths))==[100,100,100,101,125,267,263,175]
assert [len(t)-1 for t in paths]==[99,99,99,100,124,266,262,174]
assert sum(map(len,paths))==1231 and sum(len(t)-1 for t in paths)==1223
for t in paths:
    assert int(t[0][0])==0 and int(t[-1][1])==9990000000
    assert all(x[1]==y[0] for x,y in zip(t,t[1:]))
for j,lo,hi in [(2,520,2988),(4,59,2988)]:
    values=[int(r[j]) for t in paths for r in t]
    assert (min(values),max(values))==(lo,hi)
edges=sorted({int(x) for path in paths for row in path for x in row[:2]})
cells=read('panels',True)
assert len(edges)==958 and len(cells)==957
import itertools
pairs=0
for l,h,row in zip(edges[:-1],edges[1:],cells,strict=True):
    assert [l,h]==list(map(int,row[:2]))
    roots=[C(*row[i:i+2]) for i in range(2,18,2)]
    for x,y in itertools.combinations(roots,2):
        assert not x.overlaps(y)
        pairs+=1
    assert R(row[18])>R('.06662')
    if l<8950000000 or h>9010000000:assert R(row[18])>R('.067')
assert pairs==26796
print(len(cells),'common cells and',pairs,'pairs')
star=read('ep')[0]
assert star[:6]==['265','-2','2','2','4','11000']
box=[R(s)+R(0,R('1e-48')) for s in star[6:]]
display(box[:2]+box[-2:],'0.552886492130957 -0.756132082273570 0.897667354711373 0.008630636534127')
assert R('.89693')<R('.89766735')<box[-2]<R('.89766736')<R('.89894')
assert R('.00863063')<box[-1]<R('.00863064')
rounding((box[-2]-R('.897667'))*10**7,'3.55')
for k in ('5','6'):
    t=read('vertical'+k)
    assert len(t)==14 and int(t[0][0])==0 and int(t[-1][1])==8450
assert len(read('bandpaths'))==24
nodes=read('bandnodes',True)
assert list(map(lambda x:int(x[0]),nodes))==list(range(8950000,9010001,1000))+[8975001,8975100]
raw=read('continuous',True)
assert len(raw)==600
for j,row in enumerate(raw):
    assert list(map(int,row[:2]))==[8950000+100*j,8950100+100*j]
for j,a,b in [(4,'6.64','6.984'),(7,'7.12','7.608'),(10,'0.48','0.804')]:
    assert all(R(a)<R(x[j])<R(b) for x in raw)
for j,a,b,l,h in [(4,'6.98309','6.98310',8989400,8989700),
                  (7,'7.60766','7.60767',8994900,8995300),
                  (11,'.06667299','.06667303',8969000,8969300)]:
    v=[R(x[j]) for x in raw]
    fn=min if j==11 else max
    low=fn(z.lower() for z in v)
    high=fn(z.upper() for z in v)
    possible=[int(x[0]) for x,z in zip(raw,v) if not (z>high if j==11 else z<low)]
    print(j,low,high,min(possible),max(possible)+100)
    assert R(a)<low<=high<R(b)
    assert l<=min(possible)<=max(possible)+100<=h
scan={int(r[0]):r for r in read('excitation',True)}
assert len(scan)==58 and min(scan)==840000 and max(scan)==960000
assert R(scan[960000][15])>10
rounding(R(scan[897000][-1]),'0.066674474')
v=scan[900000]
waves=[C(*v[j:j+2]) for j in (1,4)]
B=[C(*v[j:j+2]) for j in (7,10)]
display([B[0].real,B[1].real,abs(B[1]),abs(sum(B))],'3.74 -3.75 7.60249 0.74225')
def conversion(b):
    return [*linear(b[0]),*linear(b[1]),abs(sum(b))]
display(conversion(B),'3.73803 5.87195 -3.74848 -6.61413 0.74225')
lo=[(4*I*w*R(2).log()).exp()*b for w,b in zip(waves,B)]
display(conversion(lo),'-44.20669 33.53908 58.84233 -26.04268 16.44378')
rd=[16*b for b in lo]
display(conversion(rd),'-707.30710 536.62533 941.47729 -416.68280 263.10052')
strain=[b*(1-R('.9')**2)**(2*I*w)/(2*w)**2 for w,b in zip(waves,rd)]
display([x for z in strain for x in [abs(z),z.arg()]],'21.75 2.61 20.84 -0.60')
controls={(s,n):[C(*p) for p in f] for s,n,i,*f in map(json.loads,open('solver.jsonl')) if i==1}
w,A,b,_=controls['0',0]
display(linear((4*I*w*R(2).log()).exp()*b),'0.001599211 -0.001054774')
w,A,b,_=controls['.8',0]
a=R('.8')
t=16*b*(4*I*w*R(2).log()+2*I*w*(1-(1-a*a).sqrt())).exp()
lam=A+(a*w)**2-4*a*w
sn=t*(lam*(lam+2)-12*I*w-12*a*w*(a*w-2))/(16*(2*w)**4)
display(linear(t)+linear(sn),'-0.240807 0.150102 -0.091123 0.061346')
bench={'.896915':'0.066673008 6.890541881 7.446722271 0.576228821',
       '.897667':'0.066797845 6.946340550 7.527320512 0.614379656',
       '.898955':'0.067604382 6.983095054 7.600665077 0.683156621',
       '.89951':'0.068178842 6.976681182 7.607666524 0.714166514',
       '.9':'0.068794182 6.960799842 7.602486016 0.742250808'}
for spin,values in bench.items():
    w,_,b,_=controls[spin,5]
    z,_,c,_=controls[spin,6]
    display([abs(w-z),abs(b),abs(c),abs(b+c)],values)
print('PASS primary extrema, table coverage, complex center, shifts and display rounding')
