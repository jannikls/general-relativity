if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
"""Weight-14 older cutoff and consistency of the Lean challenges."""
from exact import *
import flint,json,re,csv
from pathlib import Path
flint.ctx.threads=1
def legacy(m):
    # All undotted, unrestricted soft slopes and both dotted components.
    N=m-2
    C=flint.fmpz_mpoly_ctx.get(tuple(['K']+[f'q{i}' for i in range(3*N)]))
    K,*z=C.gens()
    L=[(1,0),(-K,1)]+[(s,1) for s in z[:N]]
    R=list(zip(z[N:2*N],z[2*N:]))
    T=[tuple(-sum((u+K)*v[k] for (u,_),v in zip(L[2:],R)) for k in (0,1)),
       tuple(-sum(v[k] for v in R) for k in (0,1)),*R]
    W=[[[wedge(x,y) for y in group] for x in group] for group in (L,T)]
    for host in ['seed37','seed73']:
        z=json.loads(Path('planes/evidence',host,f'm14_{m}_0.json').read_text())
        pol=[sum(math.prod(W[s][a[i]][a[j]] for s,g in enumerate(G) for i,j in g)
              for a in it.permutations(range(m))) for G in z['graphs']]
        if m==5:
            u,v=z['legacy']['rows']
            null=[[u[i]*v[j]-u[j]*v[i] for i,j in [(1,2),(2,0),(0,1)]]]
        else:
            assert not z['legacy']['rows']
            null=[[1,0],[0,1]]
        checkmat(null)
        for x in null:
            h=sum(a*v for a,v in zip(pol,x))
            assert h and h.degrees()[0]==4
            print('previous w14 cutoff',host,m,'null vector',[a//math.gcd(*x) for a in x],'degree 4, terms',len(h))
def controls():
    p=Path('planes/code')
    orig=(p/'Cert.lean').read_text()
    modified=(p/'Mutants.lean').read_text()
    assert modified.startswith(orig.rstrip())
    for i,rec in enumerate(csv.reader((p/'mutations.tsv').open(),delimiter='\t'),1):
        idx,start,end,name,old,new,witness=rec
        s='\n'.join(modified.splitlines()[int(start)-1:int(end)])
        assert int(idx)==i and s.startswith('theorem mutant'+idx)
        text=orig[orig.index('theorem '+name+' '):]
        assert s==text.replace('theorem '+name,'theorem mutant'+idx,1).replace(old,new,1)[:len(s)]
    assert i==38
    print('planes proof/statement pairing',i)
    p=Path('screens/lean')
    for postfix in ('',):
        controls,changes=[(p/(s+postfix+'.lean')).read_text().splitlines() for s in ['Controls','Mutations']]
        table=dict(csv.reader((p/('changes'+postfix+'.tsv')).open(),delimiter='\t'))
        assert len(controls)==len(changes)
        assert [i for i,(l,r) in enumerate(zip(controls,changes),1) if l!=r]==list(map(int,table))
        assert all(a.endswith(':= by decide +kernel') and b.endswith(':= by decide +kernel') for a,b in zip(controls,changes) if a!=b)
        print('screens changes',repr(postfix),len(table),'fully paired')
    for p in (Path('planes/code'),Path('screens/lean')):
        for f in sorted(p.glob('*.lean')):
            data=f.read_text()
            assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|implemented_by)\b',data)
            print('source',f,'lines',len(data.splitlines()),'theorems',len(re.findall(r'^theorem ',data,re.M)))
controls()
legacy(5)
legacy(6)
print('PASS')
