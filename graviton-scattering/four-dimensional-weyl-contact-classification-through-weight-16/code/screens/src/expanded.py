"""Replay both 148 by 148 TSV matrices, including dual sectors, without the JSON basis."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import csv,json
from pathlib import Path
from itertools import product,permutations
from math import prod
from recheck import coeff,bracket

def load(file):
    with open(Path('data')/(file+'.tsv')) as f:
        return list(csv.DictReader(f,delimiter='\t'))

def parse(t):
    if t=='-':return []
    return [tuple(map(int,e)) for e in t.split()]

def recover(row,operators):
    soft=json.loads(row['soft'])
    bits=list(map(int,row['hard_first_bits']))
    m=len(bits)
    assert m==len(soft)+2 and all(h in (0,1) for h in bits)
    c,e,d=map(int,(row['c'],row['raw'],row['balanced']))
    assert row['chart'] in ('standard','dual')
    swap=row['chart']=='dual'
    assert d==e+(4 if not swap else -4)*(bits[0]-bits[1]) and 0<=e<=16 and d>=4
    if row['kind']=='general':assert c==0 and d==4
    elif row['kind']=='plane':assert c>=1 and d>=m-c
    else:assert row['kind']=='added' and c==m-5 and d==4
    assert all(bracket(x,y)==0 for pt in soft[:c] for x,y in zip(pt,soft[0]))
    a=sum(bits)
    assert (m,a)==(int(operators[0]['m']),int(operators[0]['a']))
    graphs=[]
    for op in operators:
        pair=[parse(op[k]) for k in ('angle','square')]
        assert sum(map(len,pair))==16
        deg=list(map(int,op['per_leg'].split(',')))
        assert sum(deg)==int(op['D'])==16-2*m
        for i in range(m):
            assert [sum(i in t for t in s) for s in pair]==[deg[i]+4*(i<a),deg[i]+4*(i>=a)]
        graphs.append([(k,i,j) for k,edges in enumerate(pair) for i,j in edges])
    P=[i for i in range(m) if bits[i]]
    Q=[i for i in range(m) if not bits[i]]
    S=[[x[swap] for x in soft],[x[not swap] for x in soft]]
    u,v=[[-sum(x[i]*y[j] for x,y in zip(*S)) for j in range(2)] for i in range(2)]
    assert bracket(u,v)!=0
    values=[]
    # Interpolate at 0,-1,...,-16 to check the sign convention independently.
    for k in range(17):
        X=[(1,0),(k,1)]+S[0]
        Y=[(u[0]-k*v[0],u[1]-k*v[1]),v]+S[1]
        if swap:X,Y=Y,X
        assert all(sum(x[i]*y[j] for x,y in zip(X,Y))==0 for i,j in product(range(2),repeat=2))
        tab=[[[bracket(x,y) for y in group] for x in group] for group in (X,Y)]
        sample=[0]*len(graphs)
        for p,q in product(permutations(P),permutations(Q)):
            r=p+q
            for j,g in enumerate(graphs):
                sample[j]+=prod(tab[f][r[i]][r[h]] for f,i,h in g)
        values.append(sample)
    return [(-1)**e*x for x in coeff(values,e)]

def main():
    tags={r['row']:r for r in load('probes')}
    ops=load('operators')
    assert len(ops)==148 and len(tags)==296
    for test in ('fourth','augmented'):
        rows=load(test)
        assert len(rows)==148
        for line in rows:
            name=line.pop('probe')
            tag=tags.pop(name)
            assert list(line)==[o['column'] for o in ops]
            assert name[0]==test[0].upper() and (tag['kind']=='general')==(test=='fourth')
            key=name[2:].split('_')[0]
            block=[o for o in ops if o['column'].split('_')[0]==key]
            values=recover(tag,block)
            compare={op['column']:v for op,v in zip(block,values)}
            assert all(compare.get(k,0)==int(v) for k,v in line.items())
        print(test,len(rows),'rows including dual chart and off-block zeros verified')
    assert not tags
    print('PASS')
if __name__=='__main__':main()
