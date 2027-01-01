"""Alternative source contraction at symbolic angle on the two-free-data GR solutions.
Expose the existing reconstruction/connection by adding a local return in memory only.
No differentiation of any curvature product tensor in the independent contraction."""
from pathlib import Path
from itertools import product
from functools import lru_cache
import flint
flint.ctx.threads=1
s=Path('src/variation.py').read_text()
hit='    return [source(T,'
if s.count(hit)!=1:raise RuntimeError('geometry hook')
d={'__name__':'tensor_check'}
exec(compile(s.replace(hit,'    if full==2:return locals()\n'+hit),'src/variation.py','exec'),d)
def check(l,e):
    d.update(ell=l,even=e,link=None,extra=None)
    h,d['link']=d['reduced']()
    target=d['geometry'](h,full=True)
    loc=d['geometry'](h,full=2)
    g,inv,G,R,M,J,K,P,star=[loc[k] for k in ('g','gi','G','R','R2','T','K','pon','dual')]
    riem=lru_cache(None)(loc['riem'])
    A=range(4); pairs=list(product(A,repeat=2))
    zero=d['J']()
    def su(it):return sum(it,zero)
    def require(x,*msg):
        if any(x.part(0,i) for i in [0,1]): raise ValueError(msg,x)
    for k in pairs:require(loc['Ric'][k],'GR',k)
    # First two indices covariant. Last two are raised only when mixed is true.
    @lru_cache(None)
    def grad(mixed,k,i):
        T=M if mixed else R
        y=T[k].d(i)
        for j,a in enumerate(k):
            for b in A:
                co=G[a,i,b] if mixed and j>=2 else -G[b,i,a]
                if co:y+=co*T[k[:j]+(b,)+k[j+1:]]
        return y
    @lru_cache(None)
    def comm(k,i,j):
        y=zero
        for p,a in enumerate(k):
            for b in A:
                co=riem(a,b,i,j) if p>=2 else -riem(b,a,i,j)
                if co:y+=co*M[k[:p]+(b,)+k[p+1:]]
        return y
    ij=[(a,i) for a,i in pairs if inv[a,i]]
    def hess(x,i,j):return x.d(j).d(i)-su(G[b,i,j]*x.d(b) for b in A)
    for case,(scalar,curv,fac,alg) in enumerate([(None,None,3,J*d['Q'](1,4)),(K,R,4,K*K*d['Q'](1,2)),(P,star,4,zero)]):
        if case:H={(i,j):hess(scalar,i,j) for i,j in pairs}
        def dd(m,n):
            val=zero
            for a,i in ij:
                for b,j in ij:
                    if case:x=H[i,j]*curv[a,m,n,b]
                    else:
                        x=zero
                        for c,f in pairs:
                            if c>=f:continue
                            left=(a,m,c,f);right=(c,f,n,b)
                            x+=2*(comm(left,i,j)*R[right]+grad(True,left,j)*grad(False,right,i))
                    val+=inv[a,i]*inv[b,j]*x
            return val
        D={k:dd(*k) for k in pairs}
        E={(m,n):g[m,n]*alg-(D[m,n]+D[n,m])*fac for m,n in pairs}
        tr=su(inv[k]*E[k] for k in ij)
        for k in pairs:require(E[k]-g[k]*tr*d['Q'](1,2)-target[case][k],l,e,case,k)
        print('Bianchi + algebraic trace agrees',l,e,case,'16 components x background and wave',flush=True)
for l,e in product([2,3],[False,True]):check(l,e)
