"""Exact joins without squared-frequency sampling. Also test a reduced physical proof."""
from pathlib import Path
from fractions import Fraction as F
import csv,collections,io,sys
P=Path(__file__).resolve().parent
B=P
I=B/'inputs'
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
assert __debug__
rows=read(I/'Coverage/status.csv')
parents=read(I/'ModeBounds/remaining.csv')
assert len(rows)==len(parents)==617
spans=collections.defaultdict(list)
windows=read(I/'Contours/contours.csv')+read(I/'Coverage/contours.csv')
assert len(set(int(v['id']) for v in windows))==len(windows)==723
C={};limits={}
for j,(v,p) in enumerate(zip(rows,parents)):
    assert int(v['row'])==j and all(p[k]==v[k] for k in p if k!='status')
    l=int(v['ell'])
    assert C.setdefault(l,F(v['C']))==F(v['C'])
for r in windows:
    a,b=map(F,[r['Im_min'],r['Im_max']])
    assert F(r['Re_min'])<=0 and F(r['Re_max'])>=F('8.9') and a<b
    assert r['crossings']==r['winding']=='0' and F(r['margin_ge'])>0
    spans[int(r['ell'])].append((a,b,int(r['id'])))
def end(l,a,omit=0):
    path=[]
    while True:
        candidates=[(v,w) for u,v,w in spans[l] if w!=omit and u<=a<v]
        if not candidates:return a,path
        a,i=max(candidates)
        path.append(i)
def ledger(omit=0):
    gaps=[];tags=collections.Counter()
    for j,r in enumerate(rows):
        l=int(r['ell']);x=F(r['Im_min']);y=F(r['Im_max'])
        u=limits[l]
        hit,_=end(l,x,omit)
        if x*x>=u:t='BULK'
        elif hit>=y:t='COUNTED'
        elif hit*hit>=u:t='COMBINED'
        elif l>=99:t='DEGREE'
        else:gaps.append(j);continue
        if not omit:assert r['status']==t
        tags[t]+=1
    return gaps,tags
def main():
    for l in range(194):
        limits[l]=min(723**2,C[l]**2*l*(l+1)) if l>=2 else 723**2
    assert not ledger()[0]
    print('ledger',ledger()[1])
    assert ledger(6077)[0]==[2]
    assert all(ledger(k)[0]==[6] for k in range(6107,6112))
    tile=next(a for a in spans[0] if a[2]==6077)
    assert tile==(F('652.380'),F('671.860'),6077)
    assert sorted(spans[0]).index(tile)==21+sum(k<6000 for _,_,k in spans[0])
    print('6077 deletion',ledger(6077)[0],'6107 through 6111',[ledger(k)[0] for k in range(6107,6112)])
    base=read(I/'ModeBounds/contours.csv')
    used=[];unused=[];peak=(0,0)
    for l in range(1,100):
        a=F(0)
        for v in sorted((v for v in base if int(v['ell'])==l),key=lambda v:F(v['Im_min'])):
            assert F(v['Im_min'])<=a and F(v['Re_min'])<=0
            assert F(v['Re_max'])>=(F('8.45') if l>=16 else F('8.9'))
            a=max(a,F(v['Im_max']))
        reached,path=end(l,a)
        if l==1:assert reached>=723
        else:
            cut=C[l]**2*l*(l+1)
            assert cut<=reached**2 and cut<722**2
            peak=max(peak,(cut,l))
        for k in path:
            if end(l,a,k)[0]**2<limits[l]:used.append(k)
            else:unused.append(k)
    assert 6022 in used
    for l in range(1,100):
        a=max(F(v['Im_max']) for v in base if int(v['ell'])==l)
        b=a
        for u,v,k in sorted(spans[l]):
            if k in used and u<=b:b=max(b,v)
        assert b*b>=limits[l],(l,b,limits[l])
    plan=io.StringIO()
    out=csv.writer(plan,lineterminator='\n')
    out.writerow(['ell','base_upper','cutoff_squared','last_needed_upper','inherited_window_ids','final_window_ids'])
    retained=[]
    for l in range(1,100):
        a=max(F(v['Im_max']) for v in base if int(v['ell'])==l)
        b=a
        seq=[]
        for u,v,k in sorted(spans[l]):
            if k in used:
                assert u<=b<v and b*b<limits[l]
                b=v
                seq.append(k)
        assert b*b>=limits[l]
        retained+=seq
        out.writerow([l,str(a),str(limits[l]),str(b),*(' '.join(str(k) for k in seq if (k>=6000)==f) for f in (False,True))])
    assert len(retained)==len(set(retained))==522 and set(retained)==set(used)
    planfile=P/'POLAR_REVIEW.csv'
    if sys.argv[1:]==['--write-list']:planfile.write_text(plan.getvalue())
    assert planfile.read_bytes()==plan.getvalue().encode()
    print("joint deletion verified",len(windows)-len(used))
    assert all(C[l]==F(37,20) for l in range(100,112))
    print('maximum angular threshold squared and ell',peak)
    print('direct path indispensable',len(used),'inherited',sum(k<6000 for k in used),'final',sum(k>=6000 for k in used))
    print('bypass',len(windows)-len(used),'of which monopole',len(spans[0]))
    assert 136320**2>1370**2*99*100
    print('PASS 1 through 99, temporal estimate needed only at 1 for the direct proof')
if __name__=='__main__':main()
