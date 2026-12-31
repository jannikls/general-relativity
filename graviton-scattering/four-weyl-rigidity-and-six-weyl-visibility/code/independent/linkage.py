"""Crosswalk JSON certificates to the exact integer stream without relying on record order."""
from spin import *
import json,re
from random import Random
from pathlib import Path
p=Path('evidence')
stream={}
with (p/'minors.txt').open() as f:
    for l in f:
        name,n,d=l.split()
        require(name not in stream,name)
        A=[list(map(int,next(f).split())) for _ in range(int(n))]
        require(all(len(row)==int(n) for row in A),name)
        require(int(fmpz_mat(A).det())==int(d)!=0,name)
        stream[name]=(A,int(d))
print('records',len(stream),'negative',sum(d<0 for a,d in stream.values()))
require(len(stream)==237)
def take(k,M):
    if M['matrix']: require(stream.pop(k)==(M['matrix'],M['det']),k)
def spinor(r):
    v=(0,0)
    while v==(0,0): v=(r.randrange(-6,7),r.randrange(-6,7))
    return v
blocks=generics=0
for file in sorted(p.glob('*.json')):
    t=json.loads(file.read_text())
    k=file.stem
    if k.startswith('block_'):
        blocks+=1
        w,n,b=[int(a) for a in k.split('_')[1:]]
        take(k+'_generic',t['generic']); take(k+'_mixed',t['mixed'])
        for cut,M in t['witnesses'].items(): take(k+'_witnesses_'+cut,M)
        rg=Random(1000*w+10*n+b)
        samples=[]
        for _ in range(6+t['dim']):
            S=[(spinor(rg),spinor(rg)) for j in range(n-2)]
            samples.append(shell(S,rg.randrange(-7,8)))
        h=(1,)*(n-b)+(-1,)*b
        for g,row in zip(t['graphs'],t['generic']['matrix'],strict=True):
            require([graphsum(samples[j],h,g) for j in t['generic']['columns']]==row,k)
            generics+=1
    elif k=='fixed':
        for name in ['weighted','stripped']: take('fixed_'+name,t[name])
    elif k=='crossing':
        for name,value in t.items():
            if name=='example':
                V=list(map(mom,value['L']))
                for j,idx in enumerate(combinations(range(6),4)):
                    require(stream.pop('volume'+str(j))==([V[i] for i in idx],value['f'][j]))
            else:
                for mode in ('bare','finite','leading','excess'): take('_'.join(['cross',name,mode]),value[mode])
    elif k.startswith(('static_','pp_')): take(k,t)
    else: raise ValueError(k)
require(not stream and blocks==42,list(stream))
print('PASS all signed records consumed once, blocks',blocks,'generic graph rows',generics)
