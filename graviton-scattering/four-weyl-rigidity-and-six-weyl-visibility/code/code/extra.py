"""Cross-check static and single beam restrictions."""
from ranks import *
from flint import fmpz_poly, fmpz_mpoly_ctx

def load_basis(w,n):
    B=[]
    for b in range(n//2+1):
        R=json.load(open(f'evidence/block_{w}_{n}_{b}.json'))
        if not R['dim']: continue
        O=[orbit(n,b,g) for g in R['graphs']]
        B.append((b,O,False))
        if n!=2*b: B.append((n-b,O,True))
    return B

def full(B,L,h):
    v=[]
    for b,O,rev in B:
        if b!=h.count(-1): v.extend([0]*len(O)); continue
        v.extend(values(O,[(t,l) for l,t in L],[-i for i in h]) if rev else values(O,L,h))
    return v

def calc(B,n,kind,syms=None,rng=None):
    if syms is None: k=fmpz_poly([0,1]); vec=[spin(rng) for i in range(n)]
    else: k,*t=syms; vec=list(zip(t[::2],t[1::2]))
    for hh in [(1,1),(1,-1),(-1,-1)]:
        cutoff=3 if hh[0]==hh[1] else 4
        if kind=='static':
            L=close([(v,v) for v in vec[:n-2]],k)
            P=[sum(col) for col in zip(*(full(B,L,hh+hs) for hs in product((1,-1),repeat=n-2)))]
            yield P,cutoff,offset(hh)
        else:
            for j in range(n-1):
                hs=(1,)*j+(-1,)*(n-2-j)
                S=[(vec[-1],v) if h==1 else (v,vec[-2]) for v,h in zip(vec,hs)]
                yield full(B,close(S,k),hh+hs),cutoff,offset(hh)
                # The conjugate chart is essential when the sum of soft momenta has rank one.
                yield full(B,[(t,l) for l,t in close(S,k)],tuple(-h for h in hh+hs)),cutoff,offset(hh)

def test(w,n):
    B=load_basis(w,n); dim=sum(len(o) for _,o,_ in B)
    result=[]
    for kind in ['static','pp']:
        rng=random.Random(900*w+n); R=Space(); T=Space()
        for i in range(dim+4):
            for P,D,off in calc(B,n,kind,rng=rng):
                Q=[fmpz_poly([p]) if isinstance(p,int) else p for p in P]
                for j in range(max(p.degree() for p in Q)+1):
                    r=[int(p[j]) for p in Q]; T.add(r)
                    if j+off>=D: R.add(r)
        # For deficient ranks verify whole coefficient space, no point-count inference.
        if kind=='static' and w==2*n and n>=6:
            assert len(R)==dim-1  # analytic kernel V^3 or V^2 Im(J)
        elif kind=='pp' and 2*n>8+(w-2*n):
            assert len(R)==0  # common-spinor selection
        elif len(R)<dim:
            H=Space()
            ctx=fmpz_mpoly_ctx.get(tuple(['k']+['s'+str(j) for j in range(2*n)]))
            s=ctx.gens()
            for P,D,off in calc(B,n,kind,syms=s):
                A=defaultdict(lambda:[0]*dim)
                for idx,p in enumerate(P):
                    for exp,v in (p+0*s[0]).terms():
                        if exp[0]+off>=D: A[exp][idx]=int(v)
                for row in A.values(): H.add(row)
            assert len(H)==len(R)
        result+= [len(R)]
        print(w,n,kind,dim,len(T),len(R),flush=True)
        with open(f'evidence/{kind}_{w}_{n}.json','w') as f: json.dump(certificate(R),f)
    return result
if __name__=='__main__': test(*map(int,sys.argv[1:]))
