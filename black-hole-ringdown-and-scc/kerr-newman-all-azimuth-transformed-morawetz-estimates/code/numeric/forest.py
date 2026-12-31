"""Exact partition, exclusions, bounds labels and provenance audit. Run on a worker."""
from pathlib import Path
from itertools import product
import sys, hashlib, math
def require(cond):
    if not cond: raise ValueError('invalid cover')
def sha(data):
    return hashlib.sha256(data).hexdigest()
def decode(raw):
    rows=iter(raw.decode('ascii').splitlines())
    for b,n in ((0,32),(2,16)):
        leaves=splits=depth=0
        faces=[0]*8
        for i,k in enumerate(product(range(32-n,32),range(8),range(8),range(8))):
            a,c,t=next(rows).split()
            require((int(a),int(c))==(b,i))
            stream=iter(t)
            def walk(lower,width,level):
                nonlocal leaves,splits,depth
                ch=next(stream)
                require(ch in ('N','A'))
                if ch=='A':
                    leaves+=1
                    depth=max(depth,level)
                    for j in range(4):
                        faces[2*j]+=lower[j]==0
                        faces[2*j+1]+=lower[j]+width[j]==1<<26
                    return
                splits+=1
                require(level<20)
                j=max(range(4),key=lambda j:width[j]*(8,1,1,2)[j])
                require(width[j]%2==0)
                width=width.copy()
                width[j]//=2
                walk(lower,width,level+1)
                lower=lower.copy()
                lower[j]+=width[j]
                walk(lower,width,level+1)
            widths=[1<<21]+[1<<23]*3
            walk([i*j for i,j in zip(k,widths)],widths,0)
            require(next(stream,None)==None)
        require(splits==0 and leaves==n*512)
        require(faces==[512 if b==0 else 0,512]+[64*n]*6)
        print('branch',b,'seeds',n*512,'leaves',leaves,'splits',splits,'depth',depth,'closed face counts',faces)
    require(next(rows,None)==None)
def main(root):
    source=sha((root/'numeric/certify.cpp').read_bytes())
    print('source',source)
    seen=set()
    for host in ('linux-a','linux-b','arm'):
        base=root/'certificates'/host
        logs=(base/'certify.log').read_text()
        require(source+'  certify.cpp' in logs and logs.rstrip().endswith('PASS'))
        for p in (256,512):
            header=f'prec={p} std_threads=2 flint_threads=1\n'
            require(logs.count(header)==1)
            body,_,rest=logs.split(header)[1].partition('TOTAL')
            require(rest.startswith(' tested=24576 accepted=24576 failed=0\n'))
            ls=body.splitlines()
            require(len(ls)==2)
            for s,b,ct in zip(ls,(0,2),(16384,8192)):
                require(s.startswith(f'branch={b} roots={ct} tested={ct} accepted={ct} failed=0 depth=0 margin_down '))
                floors=list(map(float.fromhex,s.split('margin_down ')[1].split()))
                require(len(floors)==10 and all(math.isfinite(x) and x>0 for x in floors))
                print(host,p,b,'diagnostic margins',*['%.5g'%x for x in floors])
            raw=(base/f'{p}.forest').read_bytes()
            print(host,p,sha(raw))
            seen.add(sha(raw))
            decode(raw)
    require(len(seen)==1)
    print('PASS six complete matching partitions, ten margins per branch, no exclusions')
if __name__=='__main__':main(Path(sys.argv[1]))
