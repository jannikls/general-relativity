from ranks import *
from pathlib import Path
from crossing import mom,subsets
path=Path('evidence')
def load(p): return json.loads((path/p).read_text())
tables=defaultdict(lambda:[0]*5)
def push(m,name):
    if not m['matrix']: return
    a=m['matrix']; d=m['det']
    assert d and det(a)==d
    out.write(f"{name} {len(a)} {d}\n")
    for row in a: out.write(' '.join(map(str,row))+'\n')
def visit(tree,prefix):
    if not isinstance(tree,dict): return
    if 'matrix' in tree: push(tree,prefix); return
    for key,v in tree.items(): visit(v,prefix+'_'+key)
with (path/'minors.txt').open('w') as out:
    for w,n,b in blocks():
        key=f'block_{w}_{n}_{b}'
        t=load(key+'.json')
        visit(t,key)
        assert len(t['graphs'])==t['dim']==len(t['generic']['matrix'])==len(t['mixed']['matrix'])
        for D,value in t['ranks'].items(): assert len(t['witnesses'].get(D,{}).get('matrix',[]))==value
        m=t['mult']
        for j,v in enumerate([t['dim'],t['ranks'][str(n)],t['ranks']['4']]): tables[w,n][j]+=v*m
    for (w,n),v in tables.items():
        if w>14: continue
        for j,k in enumerate(['static','pp'],3):
            T=load(f'{k}_{w}_{n}.json'); v[j]=len(T['matrix']); push(T,f'{k}_{w}_{n}')
    R=load('crossing.json'); visit(R,'cross'); visit(load('fixed.json'),'fixed')
    X=R['example']; P=list(map(mom,X['L']))
    for i,(S,d) in enumerate(zip(subsets,X['f'])): push(dict(matrix=[P[j] for j in S],det=d),f'volume{i}')
print('weight n full d>=n d>=4 static pp (last two through 14)')
for (w,n),v in sorted(tables.items()): print(w,n,*v[:5 if w<=14 else 3])
for w,expect in [(8,[3,3,3,3,3]),(10,[7,3,7,7,1]),(12,[19,10,19,18,6]),(14,[43,24,43,41,8])]:
    tot=[sum(a) for a in zip(*(v for (u,n),v in tables.items() if u==w))]
    assert tot==expect
    print('total',w,*tot)
assert [sum(v[j] for (w,n),v in tables.items() if w<=14 and (j!=2 or n<=5)) for j in range(3)]==[72,40,48]
print('all supplied block and threshold totals reproduced')
