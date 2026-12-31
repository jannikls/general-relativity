"""Upper bounds for the restricted finite-plane test. Exact multivariate identities."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import json
from flint import fmpz_mpoly_ctx,ctx
from build import orbit,table
ctx.threads=1
Z={(z['m'],z['b']):z for z in json.load(open(Path('data/screens.json'))) if z['w']==16}

def evaluate(words,tab,K):
    ans=0*K
    for coeff,word in words:
        for i in word:
            if not tab[i]:break
            coeff=coeff*tab[i]
        else:ans=ans+coeff
    return ans

def seven():
    z=Z[7,0]
    x,=z['augmented']['null']
    words=[orbit(g,7,0) for g in z['graphs']]
    for c in range(2,6):
        names=['K']+[f'r{j}' for j in range(c)]+[f'{s}{j}' for j in range(5-c) for s in 'xuv']
        R=fmpz_mpoly_ctx.get(tuple(names))
        K,*v=R.gens()
        soft=[((0,1),(u,0)) for u in v[:c]]
        soft+=[((a,1),(b,d)) for a,b,d in zip(v[c::3],v[c+1::3],v[c+2::3])]
        tab=table(soft,[1]*7,K)
        polys=[evaluate(w,tab,K) for w in words]
        p=sum(i*q for i,q in zip(x,polys))
        degree=lambda t: int(t.degrees()[0]) if t else -1
        print('m7 c',c,'degrees',list(map(degree,polys)),'combination',x,'degree',degree(p),'terms',len(p))
        assert degree(p)<=6-c
        if c==2:assert degree(p)==4
        if c>=3:assert not p
        if c==3:assert max(map(degree,polys))==4

def decompose(g,m):
    from collections import Counter
    blocks=[]
    seen=set()
    for typ,edges in enumerate(g):
        counts=Counter(map(tuple,edges))
        while counts:
            i,j=min(counts)
            vertices={i,j}
            for p,q in counts:
                if p==i:vertices.add(q)
            assert not seen.intersection(vertices)
            seen.update(vertices)
            assert len(vertices) in (2,3)
            for x in vertices:
                for y in vertices:
                    if x<y:
                        multiplicity=counts.pop((x,y))
                        assert multiplicity==4//(len(vertices)-1)
            blocks.append('IJ'[len(vertices)-2]+'+-'[typ])
    assert len(seen)==m
    return blocks

def compare():
    seven()
    for (m,b),z in Z.items():
        a=z['augmented']
        if m==8:
            blocks=[decompose(g,m) for g in z['graphs']]
            print('m8 b',b,blocks)
            assert sum(len(t)==4 for t in blocks)==a['old']
            for x in a.get('null',[]):
                assert all(not coeff or len(t)==3 for coeff,t in zip(x,blocks))
        for x in a.get('null',[]):
            for key in ('augmented','fourth'):
                out=[sum(i*j for i,j in zip(x,t)) for t in z[key]['rows']]
                assert any(out)
                if key=='augmented':assert not any(out[:a['old']])
                print('m',m,'b',b,'kernel',x,key,'image',out)
    print('PASS')
if __name__=='__main__':compare()
