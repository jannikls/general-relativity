"""Generate the transition data for exact finite return memory."""
from geometry import *
from itertools import permutations
from pathlib import Path
def data(R=14):
    v=reps[0]; D={v:0}
    for l in range(R//2):
        for w in list(D):
            if D[w]==l:
                for x in nb(w):D.setdefault(x,l+1)
    moves={x:[] for x in (v,*nb(v))}
    for p in permutations(range(4)):
        for y in product(range(2),repeat=4):
            def move(v,s):
                x,i=v
                return mov(tuple(y[j]+s[j]*x[p.index(j)] for j in range(4)),p[i],-(s[p[i]]<0)),p[i]
            if any((color(x,i) in (1,2))!=(color(*move((x,i),(1,)*4)) in (1,2)) for x in product(range(2),repeat=4) for i in range(4)):continue
            for s in product([-1,1],repeat=4):
                for w,L in moves.items():
                    x,i=move(w,s)
                    if i==v[1] and parity(x)==parity(v[0]) and (w==v or not L):
                        def norm(u):
                            a,j=move(u,s)
                            return (tuple(q-r+t for q,r,t in zip(a,x,v[0])),j)
                        L.append(list(map(norm,D)))
    I={w:i for i,w in enumerate(D)}
    assert sorted(moves[v]) and len(moves[v])==16 and list(I)[1:7]==list(nb(v))
    assert all(len(L)==1 for w,L in moves.items() if w!=v)
    def row(x):return '{'+','.join(map(str,x))+'}'
    table=[row([D[u]]+[I.get(L[0][i],len(D)) for w,L in moves.items() if w!=v]+[I[a[i]] for a in moves[v]]) for i,u in enumerate(D)]
    return 'constexpr int R=%d, N=%d;\nconstexpr int A[N][23]={\n'%(R,len(I))+',\n'.join(table)+'\n};\n'
if __name__=='__main__':Path('cert/ball.inc').write_text(data())
