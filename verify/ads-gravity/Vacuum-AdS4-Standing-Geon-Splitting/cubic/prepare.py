if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Audit tensor symmetries and emit the exact rational certificate input."""
__author__ = 'Jannik Schilling'
from fractions import Fraction as Q
from math import prod
from collections import Counter, defaultdict
from pathlib import Path
import sympy as sp

def require(ok,*args):
    if not ok: raise ArithmeticError(args)
def omega(i):
    l,n,m=map(int,i[1:].split('.'))
    return l+1+(i[0]=='A')+2*n
def magnetic(i): return int(i.split('.')[-1])
def generate(path):
    N, T, D, B = {}, {}, {}, {}
    counts=Counter()
    for line in Path(path).read_text().splitlines():
        k,i,j,l,r,n,c=line.split()
        n,c=Q(n),Q(c)
        require(n>0 and N.setdefault(i,n)==n,'norm')
        counts[k]+=1
        counts[k+' nonzero']+=bool(c)
        if k=='T':
            if r[0]=='+' or l[0]=='-':
                require(c==0,'three into one')
                counts['unbalanced']+=1
                continue
            idx=(i,*sorted((j[1:],l[1:])),r[1:])
            require(idx not in T and j[0]+l[0]+r[0]=='++-')
            T[idx]=c
        elif k=='D': D[j[1:],i,r[1:]]=c
        elif k=='B': B[j[1:],i,r[1:]]=c
        else: require(k=='U' and c==0)
    print(dict(counts))
    require((counts['T'],len(D),len(B),counts['U'])==(11218,750,6,1215))
    def tensor(i,r,j,l):
        a,b=sorted((j,l))
        return N[i]*T[i,a,b,r]*(1+(j==l))
    for (i,j,l,r),t in T.items():
        require(omega(i)+omega(r)==omega(j)+omega(l))
        require(tensor(i,r,j,l)==tensor(r,i,j,l)==tensor(j,l,i,r),'symmetry',i,j,l,r)
    for m in [0,2]:
        labels=sorted(set(i for i,j,l,r in T if magnetic(i)==m))
        A=[[int(i==b)+int(r==b)-int(j==b)-int(l==b) for b in labels]
           for (i,j,l,r),t in T.items() if magnetic(i)==m and t]
        rank=sp.polys.matrices.DomainMatrix.from_list_sympy(len(A),len(labels),A).rank()
        print('m',m,'diagonal invariants dimension',len(labels)-rank)
        require(len(labels)==18 and rank==16)
    g='P2.0.2'
    a='P2.0.0'
    require(T[g,g,g,g]/64==Q(-14703,17920) and N[g]*2/(8*64)==Q(27,128))
    require(T[a,a,a,a]/4==Q(-3663,8960))
    x=sp.Symbol('x')
    seeds={'P2.1.0':x,'P4.0.0':1-x}
    targets=[(-651980329*x**3+673396185*x**2-358711575*x+22494375)/49201152,
             (16847182891*x**3-38330631185*x**2+31825994625*x-10200766875)/4182097920]
    for b,f in zip(seeds,targets):
        p=sum(t*seeds[j]*seeds[k]*seeds[l]/4 for (i,j,k,l),t in T.items()
              if i==b and all(s in seeds for s in (j,k,l)))
        require(sp.expand(p-f)==0,'Rostworowski',b,sp.expand(p-f))
    print('HS (2.3), DS Table I, Rostworowski (112)-(113) polynomial identities PASS')
    # Phase convention rotating at omega_i / 3 times the seed correction.
    blocks=defaultdict(set)
    for (b,i,j),c in D.items():
        require(N[i]*c==N[j]*D[b,j,i] and modekey(i)==modekey(j),'D',b,i,j)
        blocks[b,*modekey(i)].add(i)
    for (b,i,j),c in B.items():
        require(N[i]*c==N[j]*B[b,j,i] and omega(i)==omega(j)==3)
    records=[]
    for (b,w,m),group in sorted(blocks.items()):
        labels=sorted(group)
        shift=T[b,b,b,b]
        def mat(i,j): return D[b,i,j]-Q(w,3)*shift*(i==j)
        if w==3:
            i,=labels
            off=B.get((b,i,'P2.0.'+str(2*magnetic(b)-m)),Q(0))
            records.append(' '.join(map(str,('ground',magnetic(b),m,mat(i,i),off))))
        else:
            # Positive diagonal symmetrizer and an exact symmetric pencil.
            p=[N[i]*mat(i,j) for i in labels for j in labels]
            poly=(sp.diag(*(sp.Rational(N[i]) for i in labels)).inv()*
                  sp.Matrix(len(labels),len(labels),p)).charpoly().as_poly()
            intervals=poly.intervals(eps=sp.Rational(1,10**13))
            require(len(intervals)==len(labels))
            for (lo,hi),mult in intervals:
                p.extend([lo-sp.Rational(1,10**14),hi+sp.Rational(1,10**14)])
            records.append(' '.join(map(str,['block' ,magnetic(b),w,m,len(labels)]+[N[i] for i in labels]+p)))
    labels=['P2.0.0','P2.1.0','P2.2.0','P4.0.0','P4.1.0','P4.2.0']
    for i,b in enumerate(labels):
        records.append(f'mode {i} {omega(b)} {N[b]}')
    for idx,t in sorted(T.items()):
        if t and all(b in labels for b in idx):
            records.append('term '+' '.join(str(labels.index(b)) for b in idx)+' '+str(t))
    print('Hamiltonian permutation identities PASS, blocks',len(blocks),'ODE terms',sum(x.startswith('term') for x in records))
    return 'R"RW(\n'+'\n'.join(records)+'\n)RW"\n'
def modekey(i): return omega(i),magnetic(i)
if __name__=='__main__': Path('input.inc').write_text(generate('tensor.tsv'))
