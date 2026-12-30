"""Recompute the symmetric response and all weighted readouts on each host."""
from four import weak,bridge,mode,avg,leg,linear,X,p,L,Q
import json,itertools,sys
def sym(tags):
    return bridge(tags)*avg(sum(weak(tags)))
records=[json.loads(line) for line in open('dim')]
modes={}
for row in records:
    tags=row['legs'].split(',')
    for mask,n,J,m,r,v in row['residues']:
        pair=tuple(sorted(tags[i] for i in range(3) if (1<<i)&mask))
        key=pair,J
        assert modes.setdefault(key,Q(r))==Q(r)
def res(a,b,J):return modes.get((tuple(sorted([a,b])),J),0)
assert res('B21','B3-2',3)==Q(64,63)
assert res('E20','E31',3)==Q(128,189)
assert res('B21','B30',3)==0 and res('E31','E3-1',2)==0
for i,row in enumerate(records):
    tags=row['legs'].split(',')
    W=sum(mode(l)[0] for l in tags);N=W+1
    I=list(map(Q,row['I0']))
    def F(t):return sum(c*(t**abs(N-j))/(N-j) for j,c in enumerate(I) if j!=N)
    assert I[N]==0 and row['N']==N and row['order']>=3
    S=sym(tags)
    assert S==(F(-1)-F(1))/8,(tags,S,F(-1),F(1))
    beta=sum((Q(1,mode(l)[0]) for l in tags if l[0]=='B'),Q(0))
    corr=sum((Q(r)*Q(v)/(W-n) for _,n,_,_,r,v in row['residues']),Q(0))
    pp=-Q(row['IprimeRaw'])/W+corr
    assert pp==Q(row['point']) and F(1)==Q(row['horizon'])
    assert Q(row['Iprime'])==Q(row['IprimeRaw'])-sum(Q(r)*Q(v) for _,n,_,_,r,v in row['residues'])
    C=-(F(1)+pp)/4
    assert C==Q(row['ms'])
    fac=1+beta/W
    delta=C-fac*S
    if i in (0,1,20,21):
        a,b,c,d=tags if i!=1 else tags[2:]+tags[:2]
        assert delta==res(a,b,3)*res(c,d,3)/21000
    elif i in (17,18):assert delta==res(*tags[:2],2)*res(*tags[2:],2)/1080
    elif i==19:assert delta==2*Q(48,35)**2/540
    elif i==22:assert delta==2*Q(64,63)**2/21000
    else:assert delta==0,(i,delta)
    if not row['residues']:
        assert Q(row['Iprime'])==((W-beta)*F(1)+(W+beta)*F(-1))/2
    print(json.dumps(dict(id=i,legs=row['legs'],Fminus=str(F(-1)),sym=str(S),fac=str(fac),ms=str(C),delta=str(delta),corr=str(corr)),sort_keys=True),flush=True)
for a,b in ((2,2),(2,3),(3,3)):
    for J in range(2,5):
        val=2*avg(leg(J)*linear('B%d0'%a)[2]*linear('B%d0'%b)[2])
        assert (not val)==((a+b+J)%2==1 or (a,b,J)==(3,3,2))
        print(json.dumps(dict(a=a,b=b,J=J,radial=str(val))))
import iwa2,todasolv,random
import closed as cl
import contextlib,io
for flip in [False,True]:
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):iwa2.main(5,5,4,flip)
    assert ('[True, True, True, True]' in buf.getvalue())!=flip
    print(buf.getvalue().strip())
for legs in [[(2,1),(2,-1),(2,2),(2,-2)],[(2,1),(2,-1),(2,2),(2,-2),(2,1)]]:
    reslist=todasolv.run(legs)
    assert all(t[2] for t in reslist)
    print('same helicity',len(legs)+1,'legs, resonance tests',len(reslist))
random.seed(73)
n=0;bad=0;nonzero=0
while n<600:
    l=[random.randint(2,6) for _ in range(4)]
    if sum(l)%2:continue
    m=[random.randint(-a,a) for a in l[:3]];m.append(-sum(m))
    if abs(m[-1])>l[-1]:continue
    a,b,c,d=[cl.Lg(x,y) for x,y in zip(l,m)]
    E=cl.EEEE(a,b,c,d)
    u=cl.EEBB(a,b,c,d)
    assert E==u+cl.EEBB(a,c,b,d)+cl.EEBB(a,d,b,c)
    assert u==cl.EEBB(c,d,a,b)
    nonzero+=bool(E)
    n+=1
print('duality',n,'nonzero E',nonzero)
