"""Recheck hard-growth minors by direct permutation sums and interpolation over Q."""
from ranks import *
from fractions import Fraction
from pathlib import Path
from crossing import amps, factors
def read(p): return json.loads(Path('evidence',p).read_text())
@lru_cache(None)
def extraction(deg,j):
    # Lagrange cardinal coefficient, including negative sample locations.
    out=[]
    for i in range(-deg//2,-deg//2+deg+1):
        p=[1]; den=1
        for h in range(-deg//2,-deg//2+deg+1):
            if h==i: continue
            p=[a-h*b for a,b in zip([0]+p,p+[0])]
            den*=i-h
        out.append((i,Fraction(p[j],den)))
    return out
def point(graphs,n,b,L,hs):
    z=[L[i] for i in order(hs)]
    T=[[[bracket(a[s],c[s]) for c in z] for a in z] for s in (0,1)]
    return [sum(prod(T[s][p[i]][p[j]] for s,i,j in graph) for p in perms(n,b)) for graph in graphs]
def interpolate(f,degree,j):
    rows=[(coeff,f(t)) for t,coeff in extraction(degree,j)]
    return [sum(x*v[i] for x,v in rows) for i in range(len(rows[0][1]))]
def main():
    checked=0
    for w,n,b in blocks():
        data=read(f'block_{w}_{n}_{b}.json')
        graphs=data['graphs']; r=data['dim']; seen={}
        if not r: continue
        rng=random.Random(w*1000+n*10+b)
        orig=[close([(spin(rng),spin(rng)) for j in range(n-2)],rng.randint(-7,7)) for _ in range(r+6)]
        gen=data['generic']; uniform=[1]*(n-b)+[-1]*b
        assert [list(t) for t in zip(*(point(graphs,n,b,orig[i],uniform) for i in gen['columns']))]==gen['matrix']
        for M in [data['mixed'],*data['witnesses'].values()]:
            assert det(M['matrix'])==M['det']!=0
            for key,row in zip(M['keys'],M['matrix']):
                S,hs,d=key
                code=str(key)
                if code not in seen:
                    # Maximum raw degree from T0 and L1 slot multiplicities.
                    deg=w-2*n+4*(hs[0]<0)+4*(hs[1]>0)
                    seen[code]=interpolate(lambda t:point(graphs,n,b,close(S,t),hs),deg,d-offset(hs))
                assert [seen[code][j] for j in M['columns']]==row
                checked+=1
    print('growth minor rows checked over Q by uncompressed permutations and Lagrange interpolation',checked)
    data=read('crossing.json'); count=0
    for name,T in data.items():
        if name=='example': continue
        for mode in ('bare','finite','leading','excess'):
            M=T[mode]
            for key,row in zip(M['keys'],M['matrix']):
                S,hs,*d=key
                def evaluate(t):
                    L=close(S,t)
                    f=1 if mode=='bare' else prod(factors(L))
                    return [v*f for v in amps(L,hs)]
                out=evaluate(3) if mode in ('bare','finite') else interpolate(evaluate,18-offset(hs),(d or [18])[0]-offset(hs))
                assert [out[j] for j in M['columns']]==row
                count+=1
    print('six-leg matrix rows checked by direct integer determinants and rational interpolation',count)
if __name__=='__main__': main()
