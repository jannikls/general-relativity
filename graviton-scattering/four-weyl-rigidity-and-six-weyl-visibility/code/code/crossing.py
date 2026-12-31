"""Six-Weyl crossing certificates. All momenta, determinants and growth polynomials integral."""
from ranks import *
from flint import fmpz_poly
k=fmpz_poly([0,1])
def mom(leg): return [x*y for x in leg[0] for y in leg[1]]
subsets=list(combinations(range(6),4))
def factors(L):
    P=list(map(mom,L))
    assert all(x[0]*x[3]==x[1]*x[2] for x in P)
    assert all(sum(c)==0 for c in zip(*P))
    return [det([P[j] for j in I]) for I in subsets]

# Independent direct polarizations of I^3,J^2,I^2 Ibar,J Jbar and conjugates.
def invs(L):
    def b(i,j): return bracket(L[i],L[j])
    def match(indices):
        if not indices: return 1
        i,*tail=indices
        return sum(b(i,j)**4*match([t for t in tail if t!=j]) for j in tail)
    def trip(t):
        i,j,h=t
        return (b(i,j)*b(j,h)*b(h,i))**2
    n=len(L)
    if n==6:
        return [match(range(6)),sum(trip((0,)+s)*trip(tuple(i for i in range(1,6) if i not in s))
                                    for s in combinations(range(1,6),2))]
    if n==3: return [trip(range(n))]
    if n in [2,4]: return [match(range(n))]
    return []

def amps(L,hs):
    P=[l for (l,t),h in zip(L,hs) if h==1]
    M=[t for (l,t),h in zip(L,hs) if h==-1]
    A=[0]*7
    if not M: A[:2]=invs(P)
    elif not P: A[-2:]=invs(M)
    elif len(P) in [2,3,4]: A[6-len(P)]=invs(P)[0]*invs(M)[0]
    return A

def axis(o): return o,(-o[1],o[0])
def background(kind,hs,rng):
    a,b=axis(spin(rng)),axis(spin(rng))
    while not bracket(a[0],b[0]): b=axis(spin(rng))
    def pp(o,h): return (o[0],spin(rng)) if h==1 else (spin(rng),o[1])
    if kind=='generic': return [(spin(rng),spin(rng)) for _ in hs]
    if kind=='stationary': return stat(rng,4)
    if kind=='plane2': return [a,a,b,b]
    if kind=='wave': return stat(rng,3)+[a]
    if kind=='pp': return stat(rng,3)+[pp(a,hs[-1])]
    p={'one':4,'pp31':3,'pp22':2}[kind]
    return [pp(o,h) for h,o in zip(hs,[a]*p+[b]*(4-p))]

def test(kind,want):
    rng=random.Random(10781094)
    R=Space(); top=Space(); base=Space(); excess=Space(); highest=-1; witness=None
    for _ in range(6):
        for hs in product((1,-1),repeat=4):
            S=background(kind,hs,rng)
            f0=factors(close(S,0)); f1=factors(close(S,1))
            F=prod(fmpz_poly([a,b-a]) for a,b in zip(f0,f1))
            assert F.degree()<=14
            assert int(F(3))==prod(factors(close(S,3)))
            if kind in ('stationary','one','plane2'): assert not F
            for hh in [(1,1),(1,-1),(-1,-1)]:
                h=hh+hs; off=offset(h)
                key=[S,h]
                vals=amps(close(S,3),h)
                base.add(vals,key)
                if not F: continue
                R.add([int(F(3))*v for v in vals],key)
                pol=[F*v for v in amps(close(S,k),h)]
                for j in range(max(p.degree() for p in pol),-1,-1):
                    d=j+off
                    if d<6: break
                    row=[int(p[j]) for p in pol]
                    if any(row):
                        highest=max(highest,d)
                        excess.add(row,[S,h,d])
                        if d==18: top.add(row,key)
                        if not witness and d==18 and int(F(3)):
                            witness=dict(S=S,h=h,f0=f0,slopes=[b-a for a,b in zip(f0,f1)],F3=int(F(3)),top=row)
    assert len(R)==len(excess)==want and highest==(18 if want else -1)
    if kind=='wave': assert len(top)==7
    print(kind,'bare',len(base),'F*',len(R),'d>=6',len(excess),'d=18',len(top),'max',highest)
    return dict(bare=certificate(base),finite=certificate(R),excess=certificate(excess),
                leading=certificate(top),sample=witness)

if __name__=='__main__':
    data={name:test(name,r) for name,r in [('generic',7),('stationary',0),('one',0),('plane2',0),
             ('pp31',2),('pp22',7),('wave',7),('pp',7)]}
    S=[((1,1),(1,1)),((2,-1),(2,-1)),((1,3),(1,3)),axis((1,2))]
    for m in range(1,100):
        L=close(S,m); f=factors(L)
        if all(f): break
    assert all(f)
    for p in permutations(range(6)):
        assert prod(factors([L[i] for i in p]))==prod(f)
    print('small witness k',m,'S',S,'hard',L[:2],'factors',f,'product',prod(f))
    print('bare ++++++',amps(L,[1]*6)[:2])
    f0=factors(close(S,0)); u=[b-a for a,b in zip(f0,factors(close(S,1)))]
    print('intercepts',f0,'slopes',u)
    assert sum(x!=0 for x in u)==14
    data['example']=dict(k=m,L=L,f=f,F=prod(f),A=amps(L,[1]*6),intercepts=f0,slopes=u)
    for i,j in combinations(range(6),2):
        X=close(stat(random.Random(i*7+j),4),m)
        rest=iter(X[2:])
        Y=[X[0] if a==i else X[1] if a==j else next(rest) for a in range(6)]
        assert not prod(factors(Y))
    print('720 permutations and all 15 choices of hard pair passed')
    with open('evidence/crossing.json','w') as f: json.dump(data,f,separators=(',',':'))
