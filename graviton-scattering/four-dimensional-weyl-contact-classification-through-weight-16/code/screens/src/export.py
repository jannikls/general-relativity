"""Materialize all parity partners, the full integer direct sums and their row labels."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import csv,json
from pathlib import Path
from math import prod
from recheck import bareiss
D=Path('data')

def table(file,fields,rows):
    with open(D/file,'w') as f:
        print(*fields,sep='\t',file=f)
        for row in rows:
            assert len(row)==len(fields)
            print(*row,sep='\t',file=f)

def label(m,b,j):return f'm{m}b{b}_{j+1:02d}'
def edges(x):return ' '.join(f'{i}{j}' for i,j in sorted(x)) or '-'
def mirror(g,a,m):
    def relabel(i): return i+a if i<m-a else i-(m-a)
    return [[(relabel(i),relabel(j)) for i,j in t] for t in reversed(g)]

def main():
    Z={(s['m'],s['b']):s for s in json.load(open(D/'screens.json')) if s['w']==16}
    summary=[];ops=[];tags=[]
    matrices={'fourth':[],'augmented':[]}
    dets={k:[] for k in matrices}
    n=0
    for row in csv.DictReader(open(D/'counts.tsv'),delimiter='\t'):
        w,m,d,a,b,*_,r=map(int,row.values())
        if w!=16:continue
        if not r:
            assert (m,min(a,b)) not in Z
            summary.append([m,d,a,b,0,0,0,0,1,1])
            continue
        z=Z[m,min(a,b)]
        flip=b>a
        assert z['n']==r
        summary.append([m,d,a,b,r,z['augmented']['old'],r,r,z['fourth']['det'],z['augmented']['det']])
        for j,g in enumerate(z['graphs']):
            if flip:g=mirror(g,a,m)
            p,q=g
            alloc=[]
            for i in range(m):
                x,y=[sum(i in e for e in l) for l in g]
                assert x-y==(4 if i<a else -4)
                alloc.append(min(x,y))
            assert sum(alloc)==d and len(p)+len(q)==16
            ops.append([label(m,b,j),m,a,b,d,','.join(map(str,alloc)),edges(p),edges(q)])
        for k,M in matrices.items():
            s=z[k]
            dets[k].append(int(s['det']))
            for j,(t,values) in enumerate(zip(s['tags'],s['rows'])):
                soft,h,c,degree=t
                raw=degree-4*(h[0]-h[1])
                kind='general' if k=='fourth' else ('plane' if j<s['old'] else 'added')
                if flip:
                    h=[1-x for x in h]
                    soft=[pt[::-1] for pt in soft]
                assert sum(h)==a
                probe=k[0].upper()+'_'+label(m,b,j)
                tags.append([probe,kind,'dual' if flip else 'standard',''.join(map(str,h)),c,degree,raw,
                             json.dumps(soft,separators=(',',':'))])
                M.append([probe]+[0]*n+values)
        n+=r
    assert len(ops)==n==len(set(t[0] for t in ops))==148
    assert len(tags)==len(set(t[0] for t in tags))==2*n
    table('ranks.tsv','m D a b dim plane fourth augmented det_fourth det_augmented'.split(),summary)
    table('operators.tsv','column m a b D per_leg angle square'.split(),ops)
    table('probes.tsv','row kind chart hard_first_bits c balanced raw soft'.split(),tags)
    for k,M in matrices.items():
        for row in M:row.extend([0]*(n+1-len(row)))
        table(k+'.tsv',['probe']+[t[0] for t in ops],M)
        d=bareiss([t[1:] for t in M])
        assert d==prod(dets[k])!=0
        print(k,n,'x',n,'nonzero digits',len(str(abs(d))))
        print('determinant',d)
        for p in (1000000007,1000000009,998244353):
            print('mod',p,d%p)
    print('PASS')
if __name__=='__main__':main()
