"""Offline integer and rational reconstruction of the signs."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,sys,csv,json,re,subprocess
from collections import defaultdict
from math import floor,ceil
import axis.verify,bands,smallq,costs,tails,identities,band_rows,endpoint_rows
from uv import check,middle,ellipse
if not __debug__:raise RuntimeError('Run without -O')
root=Path(__file__).parent.resolve()
data=root/'data'
def table(k):return list(csv.DictReader((data/(k+'.tsv')).open(),delimiter='\t'))
def manifest():
    p=root/'SHA256SUMS'
    if p.exists():
        expected={k:v for v,k in (l.split('  ',1) for l in p.read_text().splitlines())}
        for k,v in expected.items():assert hashlib.sha256((root/k).read_bytes()).hexdigest()==v,k
        print('PASS',len(expected),'SHA-256 digests')
def rows(name):
    for line in (data/(name+'.jsonl')).open():yield json.loads(line)
def low():
    angles=[0,30,45,60,90]
    labels=[(l,m) for l in range(6) for m in range(-l,l+1)]
    cells=defaultdict(list)
    sums=defaultdict(int)
    high={}
    for name in ('low','fifteen'):
        total=nodes=jobs=0
        for worker,job,lines in rows(name):
            jobs+=1
            s,l,m,*rest=job.split()
            assert s in bands.spins and (int(l),int(m)) in labels and lines
            start,count,bits=(list(map(int,rest))+[384])[:3] if rest else (-1,1,384)
            if name=='fifteen':assert bits in (384,512) and s=='0.99' and worker==name
            for line in lines:
                w=line.split()
                assert w[:3]==[s,l,m] and len(w)==(11 if name=='fifteen' else 15)
                j,i,d,n,k=map(int,w[3:8])
                assert start<=j<start+count and 0<=d<=7 and 0<=i<2**d and n>=20 and n%2==0 and k>=1
                assert bands.interval(w[-2],30)[0]>0 and bands.interval(w[-1],30)[0]>=0
                total+=1
                nodes+=n
                key=(s,int(l),int(m),j,bits)
                cells[key].append((Q(i,2**d),Q(i+1,2**d)))
                for t,col in zip(angles if name=='low' else [15],w[8:-2],strict=True):
                    x,y=bands.interval(col,23)
                    if (not t and int(m)) or (t==90 and (int(l)-int(m))%2):assert x==y==0
                    if j>=0:assert y-x<=10**14//4+2
                    if name=='low':
                        for side,v in enumerate((x,y)):sums[s,int(l),int(m),t,side]+=v
                    else:
                        p=high.setdefault((int(l),int(m),j,i,d),{})
                        assert bits not in p
                        p[bits]=x,y
        for s in (bands.spins if name=='low' else ['0.99']):
            for l,m in labels:
                for p in ([384] if name=='low' else [384,512]):
                    for j in [-1,*range(2,tails.edge_stop(s,m))]:bands.chain(cells.pop((s,l,m,j,p)))
        assert not cells
        print('PASS',name,jobs,'jobs',total,'rows',nodes,'nodes')
    assert tails.uv_tail('0.99',5)<Q(1,10**23)
    near={k:[-1,1] for k in labels}
    for (l,m,*_),vals in high.items():
        (x,y),(a,b)=vals[384],vals[512]
        assert max(x,a)<=min(y,b)
        near[l,m][0]+=min(x,a)
        near[l,m][1]+=max(y,b)
    assert len(high)==1152
    assert list(near.items())==[((int(t['ell']),int(t['m'])),[int(t['lower_e23']),int(t['upper_e23'])]) for t in table('fifteen')]
    partial={}
    for r in table('partial'):
        s,L,t=r['spin'],int(r['L']),int(r['angle_deg'])
        z=tails.uv_tail(s,5)
        for tag in ('','m0_'):
            for i,op in enumerate([floor,ceil]):
                v=Q(sum(sums[s,l,m,t,i] for l,m in labels if l<=L and (not tag or m==0)),10**23)
                v=Q(op((v+(2*i-1)*z)*10**13),10**13)
                assert v==Q(r[tag+['lower','upper'][i]])
                partial[int(s[2:]),L,t,tag,i]=v
    assert len(partial)==360
    return partial,[Q(sum(col),10**23) for col in zip(*near.values())]
def upward(x,k):
    return Q(ceil(x*10**k),10**k)
def verify():
    manifest()
    import alternative
    alternative.verify()
    for f in (check.check,middle.check,ellipse.check,tails.ir_check,smallq.verify,identities.geometry,identities.algebra):f()
    subprocess.run([sys.executable,'-B',root/'axis/pole.py'],check=True,capture_output=True)
    poles=axis.verify.verify()
    base,near=low()
    bands.verify()
    loss,parts=costs.verify(data)
    tot={(int(r['spin'][2:]),int(r['degrees'])):[Q(r[a]) for a in ('lower','upper')] for r in table('totals')}
    result={}
    for r in table('positive'):
        s,t=int(r['spin'][2:]),int(r['degrees'])
        v=lambda a:Q(r[a])
        p,h=poles[s]
        assert v('pole_lower')<=p<h<=v('pole_upper')<0
        assert base[s,5,90,'m0_',1]<0
        terms,far=loss[s]
        assert far+Q(smallq.LIMIT[s][1])<Q({90:'5.2e-8',95:'4.2e-9',99:'4.1e-10'}[s])
        trace=upward(terms[(30,45,60,90).index(t)],18)
        other=Q(smallq.LIMIT[s][int(t==90)])
        assert trace==v('trace_charge') and other==v('smallq_outer_charge') and trace+other<v('full_charge')
        assert tot[s,t]==[v('panel_lower'),v('panel_upper')]
        assert base[s,5,t,'',0]==v('T5_lower')
        x=v('T5_lower')+v('panel_lower')-v('full_charge')
        assert x>v('T_lower_strict')>0 and x-v('pole_upper')>v('contrast_lower_strict')
        result[s,t]=v('T_lower_strict')
    assert len(result)==9
    for r in table('brackets'):
        s,t=int(r['spin'][2:]),int(r['degrees'])
        v=lambda a:Q(r[a])
        charges=[upward(c,23) for c in parts[s]]
        assert charges==[v(k+'_charge') for k in ('finite','infinite','other')] and sum(charges)<v('cap')
        l,h=near if s==99 else [base[s,5,t,'',i] for i in (0,1)]
        x,y=[0,0] if s==99 else tot[s,t]
        assert [l,h,x,y]==[v(k) for k in ('T5_lower','T5_upper','band_lower','band_upper')]
        assert l+x-v('cap')==v('T_lower')
        if s==99:
            assert not r['T_upper'] and poles[99][1]<=v('opposite_bound')<0<Q('1.3947e-7')<v('T_lower')
        else:
            assert h+y+v('cap')==v('T_upper')<0<v('opposite_bound')==result[s,int(r['opposite_degrees'])]
        print('PASS',s,'endpoints',t,r['opposite_degrees'],'cap slack',float(v('cap')-sum(charges)))
    assert len(table('brackets'))==3
    band_rows.check();endpoint_rows.check()
    names=[n for f in ['FluxCore','Loss','BandData','EndpointData','Crossings'] for n in re.findall(r'^theorem (\w+)\b',(root/'lean'/(f+'.lean')).read_text(),re.M)]
    assert len(names)==len(set(names))==183
    assert (root/'lean/Check.lean').read_text()=='import Crossings\n\n'+''.join(f'#print axioms FluxCore.{n}\n' for n in names)
    print('PASS offline replay. Analytic estimates and correctness of the supplied Arb witnesses are inputs.')
if __name__=='__main__':verify()
