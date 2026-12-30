"""Independent integer and rational audit. No target Python imports or native code."""
from fractions import Fraction as F
import gzip, csv, re, json, math, hashlib
from collections import Counter, defaultdict
from pathlib import Path
assert __debug__
P=Path(__file__).resolve().parent
E,F0,G,H,T=[P/'inputs'/c for c in ('ModeBounds','Reduction','Charts','Contours','Coverage')]
def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def milli(x):
    y=F(x)*1000
    assert y.denominator==1
    return int(y)
def band(r):return int(r['ell']),milli(r['Im_min']),milli(r['Im_max'])
def shape(r):
    l,a,b=band(r)
    u=math.isqrt((b-a)**2+9002**2)+1
    assert b>a and 2*milli(r['outer_radius'])==4*F(r['sampling_radius'])*1000==2*u
    assert 2000*F(r['center_im'])==a+b and a+b>2*u
    return u*u-(b-a)**2-9002**2
def profile():
    def initial(l):
        return next(F(v) for n,v in [(1,0),(4,25),(6,'17.8'),(8,'13.6'),(25,11),(34,10),(193,'9.25')] if l<=n)
    c=list(map(initial,range(194)))
    def sched(s):
        return [tuple(map(int,m)) for m in re.findall(r'⟨(\d+), (\d+), (\d+), (\d+), (\d+)⟩',s)]
    g=sched((P/'formal/Charts/Schedule.lean').read_text())
    h=sched((P/'formal/Contours/Schedule.lean').read_text())
    i=[tuple(int(r[k]) for k in ('ell_min','ell_max','u','v','d')) for r in read(T/'currents/slabs.csv')]
    assert sorted(i)==sorted(sched((P/'formal/Coverage/Schedule.lean').read_text()))
    assert (len(g),len(h),len(i))==(9,14,9)
    for root,slabs in [(F0,[]),(G,g),(H,h),(T,i)]:
        for l in range(2,194):
            # Union of reciprocal intervals sorted anew. No advancement across a gap.
            stop=1/c[l]
            for a,b in sorted((F(u,d),F(v,d)) for x,y,u,v,d in slabs if x<=l<=y):
                assert 0<a<b
                if a<=stop:stop=max(stop,b)
            c[l]=1/stop
        for row in read(root/'status.csv'):assert c[int(row['ell'])]==F(row['C']),row
        if root==H:assert c[99]==F(37,20)
    assert {int(r['ell']):F(r['C']) for r in read(T/'currents/profile.csv')}==dict(enumerate(c[12:],12))
    assert c[94:100]==[F(137,100)]*6 and c[55:61]==[F(1707,1000)]*6
    assert c[100:112]==[F(37,20)]*12 and c[99]<F(17,10)
    assert F(340,629)==F(20,37) and F(370,629)==F(10,17)
    assert 169147**2<17**2*100**2*9900<169148**2
    print('PASS 32 closed reciprocal slabs across g/h/i, independent profile and cap joins')
    return c
def trees():
    # A full binary tree partitions its root by complementary closed halves.
    leaves=0
    for r in read(T/'currents/slabs.csv'):
        lines=(T/'currents'/(r['name']+'.tree')).read_text().splitlines()
        assert len(lines)==64*34
        n=0
        for j,line in enumerate(lines):
            k,t=line.split()
            assert int(k)==j%34
            slots=[0]
            for token in t:
                dep=slots.pop()
                assert dep<=57
                if token=='.':n+=1
                else:
                    assert token in '0123' and dep<=56
                    slots.extend([dep+1]*2)
            assert not slots
        assert n==int(r['cells'])
        leaves+=n
    assert leaves==513059
    fields=(P/'proof/fields').read_bytes()
    assert hashlib.sha256(fields).hexdigest()=='bc8a380abf9ba7ecd290b8e1485a6d422618e671b7e1cc196e1e52deed886039'
    atlas=[tuple(map(int,line.split())) for line in fields.splitlines()[::3]]
    assert len(atlas)==28
    for a,b,start,end in [(0,12,0,F(1,2)),(12,17,1,F(1,2)),(17,28,1,None)]:
        for x,h in atlas[a:b]:
            assert F(x,512)==start and ((h<0)==(a==12)) and h
            start+=F(h,640)
        assert start==end if end else start>3
    cells=Counter()
    for part,first,last in [('prefix',0,10),('middle',10,28),('suffix',28,32)]:
        lines=(T/'caps'/(part+'.tree')).read_text().splitlines()
        assert len(lines)==56*(last-first)
        for k,r in enumerate(lines):
            mode,j,shard,t=r.split()
            s=first+k//56
            m,i=divmod(k%56,28)
            assert [int(mode),int(j),int(shard)]==[m,i,s]
            x,h=atlas[i]
            slots=[(s,32)]
            for ch in t:
                v,w=slots.pop()
                assert w<=(131072 if s>=28 else 32768)
                if ch=='+':slots.extend([(2*v+1,2*w),(2*v,2*w)])
                elif ch=='x':
                    assert min(F(x,512)+F(h*z,640*w) for z in [v,v+1])>3
                    cells['skip']+=1
                else:
                    assert ch=='.'
                    cells[m]+=1
            assert not slots
    assert [cells[0],cells[1]]==[21433,1272]
    print('PASS 19584 current roots, 513059 leaves, 1792 cap roots, 21433 + 1272 leaves, strict beyond-light skips',cells['skip'])
def zones(base):
    edges=[-1,2000,4000,6000,7000,8000,8300,8450,8900]
    stops=[194,150,108,72,72,38,38,16]
    caps=[945,765,605,445,445,260,100,100]
    Z={}
    for r in read(E/'coverage.csv'):
        k=edges.index(milli(r['Re_s_ge']))
        assert milli(r['Re_s_lt'])==edges[k+1]
        for l in range(int(r['ell_ge']),int(r['ell_le'])+1):
            assert l<stops[k] and (k,l) not in Z and int(r['abs_s_lt'])==caps[k]
            assert milli(r['abs_Im_s_gt'])==(base[l] if l<108 else 0)
            Z[k,l]=int(r['abs_s_gt'])
    assert len(Z)==sum(stops)
    for (k,l),low in Z.items():
        cuts=[[(0,0),(108,35),(112,47),(118,65),(124,86),(132,114),(140,145),(150,190),(162,250),(170,310),(180,400)],
            [(0,0),(88,44),(96,70),(104,100),(115,135),(132,210)],[(0,0),(72,60),(84,110)],
            [(0,0),(53,60)],[(0,0),(44,55),(53,60)],[(0,0),(32,44)],[(0,0),(32,44)],[(0,0)]]
        assert low==max(b for a,b in cuts[k] if l>=a)
    # First slab includes zero. Its modulus lower projection uses zero, not -1 squared.
    assert edges[0]<0<edges[1] and edges[-1]==8900
    print('PASS 8 half-open real zones,',len(Z),'in-range degree pairs,',8*194-len(Z),'beyond zone stops')
def stages(original,status,old,new,c):
    prior=read(H/'status.csv')
    for j,(p,r) in enumerate(zip(prior,status,strict=True)):
        assert int(p['row'])==j and band(p)==band(r) and p['status']==r['Contours_status'] and F(p['C'])==F(r['Contours_C'])
    for src,dst in [(read(F0/'contours.csv'),read(G/'contours.csv')),(read(G/'contours.csv'),old)]:
        table={r['id']:r for r in dst}
        assert all(table[r['id']]==r for r in src)
    schedule=read(T/'stages.csv')
    populations=[]
    for ix,(r,n) in enumerate(zip(schedule,[0,4,17,17,23,23,53,109],strict=True)):
        selected=new[:n] if n!=53 else [q for q in new if int(q['ell'])>=2]
        assert int(r['contours'])==len(selected)==n
        windows=defaultdict(list)
        for q in old+selected:
            l,x,y=band(q);windows[l].append((x,y))
        gaps={}
        for j,q in enumerate(original):
            l,a,b=band(q)
            if l>=(100 if ix<5 else 99):continue
            ratio=F(prior[j]['C']) if ix<5 else c[l]
            if 3<=ix<5 and 94<=l<=99:ratio=c[l]
            edge=723000**2 if l<2 else min(723000**2,(1000*ratio)**2*l*(l+1))
            end=a
            for u,v in sorted(windows[l]):
                if u<=end:end=max(end,v)
            if end<b and end**2<edge:gaps[j]=(l,end)
        degrees=sorted({l for l,_ in gaps.values()})
        assert list(map(int,r['degrees'].split()))==degrees
        assert int(r['open_parents'])==len(gaps) and int(r['open_degrees'])==len(degrees)
        assert int(r['tail_from'])==max(degrees,default=-1)+1
        assert r['consecutive_through']==next((str(l-1) for l in degrees if l>=2),'ALL')
        assert milli(r['common_height'])==min(v for _,v in gaps.values()) if gaps else r['common_height']=='ALL'
        if ix==0:assert set(gaps)=={i for i,q in enumerate(prior) if q['status']=='PARTIAL'}
        if ix==6:assert set(gaps)=={2,5,6}
        populations.append(len(gaps))
    print('PASS inherited rows and eight stages, open parents',populations)
def proof():
    c=profile()
    trees()
    original=read(E/'remaining.csv')
    status=read(T/'status.csv')
    assert len(original)==len(status)==617
    base={};ends={};parents=defaultdict(list)
    for j,(r,q) in enumerate(zip(original,status,strict=True)):
        assert all(r[k]==q[k] for k in r if k!='status') and j==int(q['row'])
        l,a,b=band(r)
        assert shape(r)>0 and F(r['center_re'])==F('4.5') and milli(r['Re_min'])==-1 and milli(r['Re_max'])==8900
        if l not in base:base[l]=a
        assert ends.get(l,a)==a
        ends[l]=b
        parents[l].append((j,a,b))
    assert ends==dict.fromkeys(range(194),945000)
    zones(base)
    central=read(E/'contours.csv')
    assert len(central)==110
    for l in range(108):
        cells=sorted((band(r)[1:],milli(r['Re_max']),int(r['winding'])) for r in central if int(r['ell'])==l)
        ht=15495 if l<16 else 15630 if l<28 else 15740
        assert cells[0]==((-ht,ht),8450 if 16<=l<28 else 8900,2 if l<2 else 0)
        if l<2:assert cells[1:]==[((15400,base[l]),8900,0)] and base[l]==[29700,45640][l]
        else:assert base[l]==ht and len(cells)==1
    for r in central:
        assert F(r['margin_ge'])>0 and milli(r['Re_min'])==-1 and r['winding']==r['crossings']
    for l in range(108,194):
        cap=next(r for r in read(E/'coverage.csv') if milli(r['Re_s_ge'])==-1 and int(r['ell_ge'])<=l<=int(r['ell_le']))
        assert base[l]**2+8900**2<=(1000*int(cap['abs_s_gt']))**2
    print('PASS 110 central/exceptional inputs, 86 cap starts, original parent chain to 945 at each degree')
    windows=defaultdict(list)
    old=read(H/'contours.csv');new=read(T/'contours.csv')
    assert [len(old),len(new)]==[614,109]
    stages(original,status,old,new,c)
    for r in old+new:
        l,a,b=band(r)
        assert milli(r['Re_min'])==-1 and milli(r['Re_max'])==8900 and b>a
        assert F(r['margin_ge'])>0 and r['winding']==r['crossings']=='0'
        assert int(r['top'])+2-int(r['m'])==int(r['alias_exp'])<0
        windows[l].append((a,b,int(r['id'])))
    ids={int(r['id']):band(r) for r in new}
    assert len(ids)==109 and ids[6077]==(0,652380,671860)
    assert ids[6100][2]==ids[6101][1]==523120
    assert min(shape(r) for r in new)>0
    assert [ids[k] for k in range(6107,6112)]==[(1,u,v) for u,v in zip([640000,659480,678960,698440,717920],[659480,678960,698440,717920,723000])]
    assert ids[6106][2]==640000
    listed=Counter(int(k) for q in status for k in q['new_counts'].split())
    assert set(listed)==set(ids)
    assert len({int(r['id']) for r in old+new})==723
    joined=[(a,b) for a in new for b in new if band(a)[0]==band(b)[0] and band(a)[2]==band(b)[1]]
    assert len(joined)==78
    total=solves=0
    for t,r in zip(read(T/'trials.csv'),new,strict=True):
        k=int(r['id'])
        l,u,v=ids[k]
        path=T/f'grids/{k-6000:03d}.'
        j,g=(json.loads(Path(str(path)+key+'.json').read_text()) for key in ('geometry','grids'))
        assert t['status']=='PASS' and int(t['id'])==k and band(t)==band(j)==ids[k]
        assert int(j['parent'])==int(t['parent']) and int(original[int(j['parent'])]['ell'])==l
        assert all(F(j[key])==F(r[key]) for key in ('sampling_radius','outer_radius','center_im'))
        assert (g['ell'],g['index'],g['order'],g['top'])==(l,k-6000,312,int(r['top']))
        assert int(t['m'])==int(r['m'])==g['m']==len(Path(str(path)+'points').read_bytes().splitlines())
        assert sum(b*b for b in g['beta'])<900**2
        total+=int(r['m'])
        solves+=int(t['solves'])
    assert (total,solves)==(604672,768192)
    print('PASS 109 grid domains and lengths,',total,'nodes,',solves,'recorded solves,',len(joined),'new touching pairs')
    print('PASS 614 inherited and 109 new rectangles. Minimum new squared corner slack in units of 1/4000000',min(shape(r) for r in new))
    signed=read(T/'winding.csv')
    assert Counter((int(r['id']),r['direction'],r['test']) for r in signed)==Counter((n,d,test) for n in ids for d in ('CCW','CW') for test in ('physical','injected'))
    for r in signed:
        assert int(r['winding'])==int(r['crossings'])==(0 if r['test']=='physical' else 1 if r['direction']=='CCW' else -1)
        assert F(r['margin_ge'])>0 and F(r['error_le'])>0
    plan=read(H/'compact_disks.csv');audit=read(T/'compact_audit.csv')
    used=[];kinds=Counter()
    for j,(a,q) in enumerate(zip(plan,audit,strict=True)):
        l,x,y=band(a)
        assert shape(a)>0 and (l,x,y)==band(q) and int(q['index'])==j
        assert all(a[t]==q[t] for t in ('parent','local_index'))
        assert int(original[int(q['parent'])]['ell'])==l
        cut=x
        if q['count_id']:
            n=int(q['count_id']);used.append(n)
            m,u,v=ids[n]
            assert l==m and u<=x<v
            cut=min(v,y)
        if cut<y:assert l>=2 and cut**2>=(1000*c[l])**2*l*(l+1)
        kind='COUNTED' if cut==y else 'ANGULAR' if cut==x else 'MIXED'
        assert q['disposition']==kind
        kinds[kind]+=1
    assert sorted(used)==sorted(ids) and kinds=={'COUNTED':103,'ANGULAR':19,'MIXED':6}
    print('PASS 436 signed rows, compact dispositions',dict(kinds))
    # Work in squared thousandths, preserving all isolated endpoints. q=t^2 is
    # monotone on [0,infinity), so even irrational angular thresholds are exact.
    lim=[min(723000**2,(1000*c[l])**2*l*(l+1)) if l>=2 else 723000**2 for l in range(194)]
    def missing(l,a,b,spans,capped=True):
        pts={a*a,b*b}
        for u,v,_ in spans:
            pts.update(x*x for x in (u,v) if a<x<b)
        if a*a<lim[l]<b*b:pts.add(lim[l])
        pts=sorted(pts)
        pieces=[(v,v) for v in pts]+list(zip(pts,pts[1:]))
        return [(x,y) for x,y in pieces if not (capped and l>=99) and (x+y)<2*lim[l] and
                not any(2*u*u<=x+y<=2*v*v for u,v,_ in spans)]
    tags=Counter();seams=0;tags_changed=Counter();npoints=0
    detailed=['row,ell,start_milli,end_milli,tag,cap_squared_milli,endpoint_tests,open_interval_tests,missing']
    for l in range(194):
        spans=windows[l]
        for j,a,b in parents[l]:
            if a*a>=lim[l]:tag='BULK'
            else:
                # Full count requires a chain across the whole parent, without using caps.
                reach=a
                for u,v,_ in sorted(spans):
                    if u<=reach:reach=max(reach,v)
                if reach>=b:tag='COUNTED'
                elif not missing(l,a,b,spans,False):tag='COMBINED'
                elif l>=99:tag='DEGREE'
                else:raise AssertionError((j,l,reach))
            assert not missing(l,a,b,spans)
            assert status[j]['status']==tag,(j,status[j]['status'],tag)
            tags[tag]+=1
            if status[j]['Contours_status']=='PARTIAL':tags_changed[tag]+=1
            cuts={a*a,b*b}|{w*w for u,v,_ in spans for w in (u,v) if a<w<b}
            if a*a<lim[l]<b*b:cuts.add(lim[l])
            detailed.append(f'{j},{l},{a},{b},{tag},{lim[l]},{len(cuts)},{len(cuts)-1},0')
            npoints+=len(cuts)
        assert not missing(l,base[l],945000,spans)
        seams+=sum(1 for u,v,_ in spans for x,y,k in spans if x==v)
    assert tags=={'COUNTED':210,'COMBINED':33,'BULK':258,'DEGREE':116}
    assert tags_changed=={'COUNTED':10,'COMBINED':26}
    print('PASS 617 parents',dict(tags),'upgrades',dict(tags_changed),'same-degree touching pairs',seams)
    print('Parent partition per sign',npoints,'point strata',npoints-617,'open strata including degree exclusions')
    flags=Counter()
    for n,(l,a,b) in ids.items():
        others=[w for w in windows[l] if w[2]!=n]
        for key,z in [('deleted',[]),('left',[(a+1,b,n)]),('right',[(a,b-1,n)])]:
            failures=[j for j,x,y in parents[l] if missing(l,x,y,others+z)]
            if failures:flags[key]+=1
            if key=='deleted':assert bool(failures)==(n!=6022)
            if n==6077:assert failures==[2]
            if 6107<=n<=6111:assert failures==[6]
    print('New rectangles with a gap under each perturbation',dict(flags))
    for l in range(99):
        for u,v,_ in windows[l]:
            if u==v:raise AssertionError('zero width')
        reach=base[l]
        for u,v,n in sorted(windows[l]):
            if u<=reach:reach=max(reach,v)
        assert reach**2>=lim[l]
        if l in (0,1,21,53,54,55,57,71,73,93,94,98):print('JOIN',l,'reach',reach,'squared slack',reach**2-lim[l])
    assert not missing(99,base[99],945000,windows[99],False)
    assert max(((1000*c[l])**2*l*(l+1),l) for l in range(2,100))==(18581310000,99)
    kept=set()
    for l in range(1,100):
        def reach2(skip):
            end=base[l]
            for u,v,k in sorted(windows[l]):
                if k not in skip and u<=end:end=max(end,v)
            return end*end
        keys={k for u,v,k in windows[l]}
        kept.update(k for k in keys if reach2({k})<lim[l])
        assert reach2(keys-kept)>=lim[l]
    assert len(kept)==522 and len(kept.intersection(ids))==84 and 6022 in kept
    print('PASS reduced polar cover, 438 inherited and 84 final windows, modulus only at degree one')
    print('PASS degree 99 also covered without restricted cap. Reflected bands give the same partition.')
    return '\n'.join(detailed)+'\n'
if __name__=='__main__':
    import sys
    p=P/'evidence/parents.csv'
    text=proof()
    if sys.argv[1:]==['--record']:p.write_text(text)
    assert p.read_text()==text
