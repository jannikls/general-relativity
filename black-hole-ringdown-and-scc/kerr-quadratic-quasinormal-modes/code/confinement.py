"""Fixed b, linear infinite bilateral and angular determinant, root enclosure and chart link."""
from engine import *
import json,csv,platform
def solve(row):
    k=row['k']
    b=(R(10)**-k*(2-R(10)**-k)).sqrt()
    a=1-R(10)**-k
    j=round(float(b*34*10000/R(19999).sqrt()))
    tab=next(d for d in csv.DictReader(open('charts.csv')) if d['m']=='2' and d['n']=='0' and d['type']=='ZDM' and int(d['index'])==j)
    assert abs(b-R(tab['bc']))<R(tab['h'])
    seed=[C(tab[c+'_re'],tab[c+'_im']) for c in ('x','A','z')]
    def evals(X,N=160,L=20):
        det,A,z=X
        w=1-b*det/2
        par=coeff(2,b,w,A)
        t=par[0]
        F,U,V,T=determinants(par,z,N,L)
        assert all(lo(q)>0 for q in T) and z.imag>1 and (-t).imag<0
        y=R(1)/2+I*(det-2*b/(1+a))-z
        assert abs(y)<R('.1')
        G=angle(2,a*w,A,100)
        D=(-t)**(-2*z)*pair(t,-z)*V/(pair(t,z)*U)*(1+y).gamma()*(y+2*z).rgamma()
        H=y-(2*b)**(-2*z)*D
        assert all(q.is_finite() for q in (G,F,H))
        return [G,F,H]
    X=[x.mid() for x in seed]
    for _ in range(5):X,_J=newton(lambda x:[f.mid() for f in evals(x,82,12)],X,R('1e-12'))
    for _ in range(2):X,_J=newton(lambda x:[f.mid() for f in evals(x)],X,R('1e-16'))
    r=R('1e-21');big=R('1e-6');h=R('1e-14')
    assert all(abs(v-y)+r<R(t) for v,y,t in zip(X,seed,['.015','.025','.012']))
    f=evals(X)
    high=list(map(up,evals([x+box(big) for x in X],82,12)))
    # Difference quotient disks enclose the exact Jacobian at X.
    columns=[]
    for i in range(3):
        q=evals([x+h*int(i==l) for l,x in enumerate(X)])
        columns.append([(u-v)/h+box(m*h/(big*(big-h))) for u,v,m in zip(q,f,high)])
    B=M(columns).transpose().inv()
    bound=max(sum(up(B[i,l])*(up(f[l])+high[l]*r*r/(big*(big-r))) for l in range(3)) for i in range(3))
    assert bound<r/2,(bound,f)
    p=X[0]+box(r)
    star=C(*[(R(x)/10**30).union(R(y)/10**30) for x,y in row['Pstar'][:2]])
    p0=C(R('2.050928966177987924674')+R(0,'1e-20'),'.5')
    assert abs(p-star)<2*b
    assert abs(star-p0)>R('4.85e-6') and abs(star-p0)<R('4.90e-6')
    if k>=12:assert abs(p-star)<abs(star-p0)
    if k>=16:assert abs(p-p0)>R('4.8e-6')
    def enc(v):
        return [int((v.lower()*10**20).lower().floor().unique_fmpz()),int((v.upper()*10**20).upper().ceil().unique_fmpz())]
    return dict(k=k,chart=j,P=[enc(p.real),enc(p.imag)],error=enc(abs(p-star)),shift=enc(abs(star-p0)),gain=float(bound/r))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=300;ctx.threads=1
    for v in map(json.loads,open('records/leading/1.jsonl')):print(json.dumps(solve(v),sort_keys=True),flush=True)
