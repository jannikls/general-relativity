"""Six-leg experiment. Volumes by Laplace expansion over Z[k]."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from contacts import *
from itertools import chain
def volume(P):
    return sum((-1)**(i+j+1)*wedge(P[i][:2],P[j][:2])*wedge(*(P[t][2:] for t in range(4) if t!=i and t!=j))
               for i,j in combinations(range(4),2))
def momenta(L):
    P=[[a*b for a in l for b in t] for l,t in L]
    assert all(sum(x)==0 for x in zip(*P))
    assert all(p[0]*p[3]==p[1]*p[2] for p in P)
    return P
def volumes(P):
    return [volume(q) for q in combinations(P,4)]
def match(V):
    if not V: return 1
    return sum(wedge(V[0],V[j])**4*match(V[1:j]+V[j+1:]) for j in range(1,len(V)))
def triple(V):
    return prod(wedge(x,y)**2 for x,y in combinations(V,2))
def pair3(V):
    return sum(triple([V[0],V[i],V[j]])*triple([V[m] for m in range(1,6) if m not in (i,j)])
               for i,j in combinations(range(1,6),2))
def pure(L,h):
    X=[p[0] for p,s in zip(L,h) if s==1]
    Y=[p[1] for p,s in zip(L,h) if s==-1]
    out=[0]*7
    if len(X)==6: out[:2]=match(X),pair3(X)
    if len(Y)==6: out[5:]=match(Y),pair3(Y)
    if len(X) in (2,4): out[len(Y)]=match(X)*match(Y)
    if len(X)==3: out[3]=triple(X)*triple(Y)
    return out
def bg(kind,h,g):
    if kind=='stationary': return soft(g,4,True)
    if kind=='generic': return soft(g,4,False)
    if kind=='cross':
        o=spin(g)
        return soft(g,3,True)+[(o,(-o[1],o[0]))]
    A=spin(g); B=spin(g)
    while not wedge(A,B): B=spin(g)
    axes=[(x,(-x[1],x[0])) for x in (A,A,B,B)]
    if kind=='plane22': return axes
    assert kind=='pp22'
    return [(x,spin(g)) if u==1 else (spin(g),y) for (x,y),u in zip(axes,h)]
def run(kind):
    rng=Random(7201119); K=fmpz_poly([0,1]); zero=0*K
    spaces={d:Rows() for d in (6,12,16,17,18,19)}
    hi=0; example=None
    for i in range(4):
        for hs in product((1,-1),repeat=4):
            S=bg(kind,hs,rng)
            L=legs(S,K); V=volumes(momenta(L))
            assert all((v+zero).degree()<=1 for v in V) and (V[-1]+zero).degree()<=0
            F=prod(V)+zero
            if not F: continue
            assert F.degree()<=14
            for hh in product((1,-1),repeat=2):
                h=hh+hs
                pol=[F*p for p in pure(L,h)]
                for d in range(22,5,-1):
                    r=[int(p[d-2*(hh[0]-hh[1])]) for p in pol]
                    if any(r):
                        hi=max(hi,d)
                        for D,T in spaces.items():
                            if d>=D: T.add(r,[S,h,d])
                        if example is None and d==18 and int(F(1)):
                            example=[S,h,volumes(momenta(legs(S,1))),int(F(1)),r]
    print(kind,'max',hi or 'zero','threshold ranks',[(d,len(t)) for d,t in spaces.items()])
    assert hi<=18 and not spaces[19]
    if kind in ('plane22','stationary'): assert not hi
    else:
        assert hi==18 and len(spaces[12])==7
        if kind!='pp22': assert len(spaces[18])==7
    return dict(example=example,ranks={d:t.pack() for d,t in spaces.items()})
if __name__=='__main__':
    data={s:run(s) for s in ('generic','cross','pp22','stationary','plane22')}
    S,h,V,F,r=data['cross']['example']
    P=momenta(legs(S,1))
    assert all(prod(volumes(p))==F for p in permutations(P))
    print('cross point',P,'volumes',V,'F',F,'all 720 permutations')
    with open('evidence/volumes.json','w') as f: json.dump(data,f,separators=(',',':'))
