"""Read the Laurent records with the same algorithm over Q or the prime field."""
import json,sys
from fractions import Fraction as F
from pathlib import Path
from combine import root
def read(file,targets,sectors,p):
    d=json.loads(file.read_text())
    def value(x):
        f=F(x)
        return f if not p else (f.numerator*pow(f.denominator,-1,p))%p
    def equal(a,b):return not value(a-b)
    def at(j,k):
        if j[0]>k:return 0
        assert k-j[0]+1<len(j),(file,j,k)
        return value(j[k-j[0]+1])
    W=d['W'];N=W+1;raw=d['raw'];legs=d['legs'].split(',')
    assert d['legs']==targets['legs']==sectors['legs']
    assert W==sum(int(x[1]) for x in legs) and len(raw)==N+6
    beta=[F(1,int(s[1])) if s[0]=='B' else 0 for s in legs]
    assert all(t[0]>=-1 for t in raw)
    series=[at(t,0) for t in raw];poles=[at(t,-1) for t in raw]
    pole=-at(raw[N],0)*value(F(1,W));pp=-at(raw[N],1)*value(F(1,W))
    sh=[0,0];cs={}
    for b in d['tt']:
        i,j,k=[(0,1,2),(0,2,1),(1,2,0)][b['pair']]
        V=b['V'];m=b['n0'];J=b['J'];r=at(b['r'],0); odd=b['odd']
        assert not b['phys'] and J+m==int(legs[i][1])+int(legs[j][1])
        assert all(t[0]>=0 for t in V) and not at(V[N-m],0)
        for t,x in enumerate(V):
            series[t+m]-=r*at(x,1)
            poles[t+m]-=r*at(x,0)
        pole+=r*at(V[N-m],1)*value(F(1,W-m))
        pp+=r*at(V[N-m],2)*value(F(1,W-m))
        f=sum(at(x,1)*value(F(1,N-m-t)) for t,x in enumerate(V) if (N-m-t)%2)
        x12=(beta[i]+beta[j]+F(odd,J))/(2*J+m)
        x34=(beta[k]+beta[3]+F(odd,J))/(W-m)
        # Only the residue-weighted combination is guaranteed evanescent.
        outer=sum(at(x,1)*value(F(1,N-m-t)) for t,x in enumerate(V) if t!=N-m)
        deficit=outer-at(V[N-m],2)*value(F(1,W-m))-value(1+x34)*f
        g=cs.setdefault((b['pair'],J,odd),[0,0,[]])
        g[0]+=r*f;g[1]+=r*deficit;g[2].append([r*at(x,0) for x in V])
        sh[odd]+=value(F(m,4*W)*(x12+x34))*r*f
    events=[]
    for (pair,rank,odd),(f,d,L) in sorted(cs.items()):
        assert not value(d) and not any(value(sum(x)) for x in zip(*L,strict=True))
        events.append([pair,rank,odd,str(value(f))])
    assert not any(map(value,poles)) and not value(pole) and not value(series[N])
    H=sum(x*value(F(1,N-t)) for t,x in enumerate(series) if t!=N)
    sym=-sum(x*value(F(1,4*(N-t))) for t,x in enumerate(series) if (N-t)%2)
    ms=-(H+pp)*value(F(1,4))
    assert equal(ms,value(targets['ms'])) and equal(sym,value(targets['sym'])),(file,targets)
    assert equal(sh[0],value(sectors['T'])+value(sectors['S'])) and equal(sh[1],value(sectors['V'])),(file,sh)
    return dict(id=int(file.stem),ms=str(value(ms)),sym=str(value(sym)),V=str(value(sh[1])),even=str(value(sh[0])),vertices=events)
def run(path,rat=False,partial=False):
    pred=json.loads((root/'data/predictions.json').read_text())['rows']
    sectors=list(map(json.loads,(root/'data/sectors.jsonl').read_text().splitlines()))
    prime=0 if rat else (2305843009213693951 if path.name=="second" else 4611686018427387847)
    rows=[read(f,pred[int(f.stem)],sectors[int(f.stem)],prime) for f in sorted(path.glob('*.json'))]
    if not partial:assert [x['id'] for x in rows]==([0,16,17,27,28] if rat else list(range(75)))
    return dict(modulus=prime,results=rows)
if __name__=='__main__':
    for typ in ['modular','second','rational']: print(json.dumps(run(root/'data'/typ,typ=='rational')))
