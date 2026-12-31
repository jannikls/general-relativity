"""Parse every saved subdivision independently. Uses exact dyadic coordinates."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as F
from collections import Counter
import hashlib,sys,re
from pathlib import Path
def verify(path):
    bins=[Counter() for _ in range(4)]
    def walk(r,idx,den,depth):
        t=next(seq)
        if t=='O':
            assert r==3 and F(idx[0],4*den[0])*F(idx[2],den[2])>F(1,8)
            bins[r]['outside']+=1
            return
        bins[r]['tested']+=1
        bins[r]['maxDepth']=max(bins[r]['maxDepth'],depth)
        if t=='A':
            bins[r]['accepted']+=1
            bins[r]['D0']+=int(idx[1]==0 or (r==1 and idx[0]==0))
            return
        assert t in '012' and depth<21
        j=int(t)
        assert j==max(range(3),key=lambda a:F(1+int(r==0 and a==0),den[a]))
        for side in [0,1]:
            i,d=idx.copy(),den.copy()
            i[j]=i[j]*2+side
            d[j]*=2
            walk(r,i,d,depth+1)
    raw=path.read_bytes()
    lines=raw.decode().splitlines()
    assert len(lines)==4*16**3
    for p,line in enumerate(lines):
        r,i,pre=line.split()
        r,i=int(r),int(i)
        assert (r,i)==divmod(p,16**3)
        seq=iter(pre)
        walk(r,[i//256,i//16%16,i%16],[16]*3,0)
        assert next(seq,None) is None
    h=hashlib.sha256(raw).hexdigest()
    log=path.with_name(path.name.split('.')[0]+'.log').read_text()
    bits=path.name.split('.')[1]
    assert h+'  tree'+bits+'.txt' in log
    block=log.split('bits='+bits+' ')[1].split('FLINT')[0]
    for r,counts in enumerate(bins):
        record=next(x for x in block.splitlines() if x.startswith('region='+str(r)+' '))
        data={k:int(v) for k,v in re.findall(r'(\w+)=(\d+)',record)}
        assert data['failed']==0 and all(data[k]==counts[k] for k in ('tested','accepted','outside','D0','maxDepth')), (r,data,counts)
    print(path.name,h,'accepted',sum(x['accepted'] for x in bins),'closed D=0',sum(x['D0'] for x in bins))
    return h
files=list(sorted(Path(sys.argv[1]).glob('*.tree')))
assert {f.name for f in files} == {f"{host}.{bits}.tree"
    for host in ("arm","limited","linux") for bits in (256,512)}
hashes=set(map(verify,files))
assert len(hashes)==1
print('distinct verified trees',len(hashes))
