from certify import *
state={}
for seg in read('survey-tail').split('UNIFORM ')[1:]:
 a=seg.split('BUDGET ')[1].split()[0]
 assert balls(seg)[0].contains(Q(a))
 assert balls(seg.split('SOFT raw density omitted ')[1])[0].hi<Q('2.907e-17')
 lo,hi,b=balls(seg.split('BUDGET ')[1])
 assert b.hi<Q('5e-5')
 t=0; modes={};seen=set()
 for line in seg.splitlines()[1:47]:
    l,m,start,end,rest=line.split(' ',4)
    seen.add((int(l),int(m)))
    charges=re.findall(r'\[[^]]+\]|\b0\b',rest)
    assert len(charges)==2
    t+=sum(ball(p).hi for p in charges)
    if int(l)<24 and Q(start)<Q(end):modes[l,m]=[ball(start),ball(end)]
 assert seen=={(l,m) for l in range(2,25) for m in (-2,2)} and t<Q('5e-5')
 state[a]=modes
limits={p[1]:[I(Q(x),Q(y)) for x,y in re.findall(r'\[([-0-9.]+), ([-0-9.]+)\]',' '.join(p))] for line in Path('limits.md').read_text().replace('−','-').splitlines() if line.startswith('| 0.9') for p in [line.split()]}
done=set()
for seg in read('survey').split('BEGIN ')[1:]:
 a=seg.splitlines()[0]
 modes=state[a];assert len(modes)==12
 n=int(seg.split('PLAN ')[1].splitlines()[0])
 assert list(map(int,re.findall(r'^soft (\d+) ',seg,re.M)))==list(range(2,21))
 ss=balls(seg.split('SHIFT ')[1])[0]
 rows=sorted((int(x.split()[1]),x) for x in seg.splitlines() if x.startswith('P '))
 assert [i for i,x in rows]==list(range(n))
 total=zero
 for j,line in rows:
    _,_,l,m,method,_=line.split(' ',5)
    mid,r,v=balls(line)
    assert int(method) in ((0,1) if int(m)==2 else (2,))
    assert r.lo>0 and (mid-r).meet(modes[l,m][0])
    modes[l,m][0]=mid+r
    total+=v
 assert all(x.meet(y) for x,y in modes.values())
 c=balls(seg.split('COMPACT ')[1])[0]
 assert c.meet(total)
 op,raw,ol,oh,rl,rh=balls(seg.split('RESULT ')[1])
 co=I(ol.lo,oh.hi);z=I(rl.lo,rh.hi)
 assert co.meet(op) and z.meet(raw) and (co-ss).meet(z)
 assert co.lo<=c.hi-Q('5e-5') and co.hi>=c.lo+Q('5e-5')
 assert len(limits[a])==3
 for val,box in zip([co,ss,z],limits[a]):assert val.below(box.lo,box.hi),(a,val,box)
 print('PASS',a,n,co.show(9),ss.show(16),z.show(9))
 done.add(a)
assert done==set(state)==set(limits) and len(done)==6
