"""Exact 4D vacuum and Maxwell field equations, n = omega = 1. Pure rational arithmetic."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache

# Laurent monomials in w, H through H'''', O through O''', twist, electric and magnetic fields.
N = 13
one = (0,) * N
def shift(k, i, step):
    return k[:i] + (k[i] + step,) + k[i+1:]

class Poly(dict):
    def __init__(self,x=0):
        if isinstance(x,dict):
            super().__init__((k,v) for k,v in x.items() if v)
        else:
            super().__init__({one:Q(x)} if x else {})

    def __add__(self,x):
        d = self.copy()
        for k,v in aspoly(x).items():
            d[k] = d.get(k,0)+v
        return Poly(d)
    __radd__=__add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})
    def __sub__(self,x):
        return self + (-x)
    def __rsub__(self,x):
        return (-self) + x
    def __mul__(self,x):
        d={}
        for k,v in aspoly(x).items():
            for a,b in self.items():
                m=tuple(i+j for i,j in zip(k,a))
                d[m]=d.get(m,0)+v*b
        return Poly(d)
    __rmul__=__mul__
    def by(self,i):
        return Poly({shift(k,i,-1):v for k,v in self.items()})
    def coeff(self,i):
        return Poly({shift(k,i,-1):v for k,v in self.items() if k[i]==1})
    def D(self,j):
        d={}
        for k,v in self.items():
            for i in ((0,) if j==1 else range(1,N) if j==3 else ()):
                if not k[i] or i==10: continue
                if i in (11,12):
                    m=shift(shift(k,i,-1),23-i,1)
                    d[m]=d.get(m,0)+(-2 if i==11 else 2)*v*k[i]
                    continue
                if i in (5,9): raise ArithmeticError('jet order')
                m=shift(k,i,-1)
                if i: m=shift(m,i+1,1)
                d[m]=d.get(m,0)+v*k[i]
        return Poly(d)

def aspoly(x):
    return x if isinstance(x,Poly) else Poly(x)

def compute(variable):
    w,H,h1,h2,h3,h4,O,o1,o2,o3,L,E,P = (Poly({shift(one,j,1):Q(1)}) for j in range(N))
    if not variable: L=Poly(2)
    I=range(4)
    def mat(rows):
        return {(i,j):aspoly(rows[i][j]) for i,j in product(I,repeat=2)}
    # u,w,phi,r with q = -w^2 du^2 + 2 du dw, alpha = dphi - 2w du
    g=mat([[w*w*(L*L*H-1),1,-L*w*H,0],[1,0,0,0],[-L*w*H,0,H,0],[0,0,0,Poly(1).by(1)]])
    v=mat([[0,1,0,0],[1,w*w,L*w,0],[0,L*w,Poly(1).by(1),0],[0,0,0,H]])
    nz=[(i,j) for i,j in v if v[i,j]]
    for i,j in g:
        if sum(g[i,k]*v[k,j] for k in I) - int(i==j): raise ValueError('inverse')
    cache=lru_cache(None)
    @cache
    def G(i,j,k):
        return Q(1,2)*sum(v[i,l]*(g[l,j].D(k)+g[l,k].D(j)-g[j,k].D(l)) for l in I)
    @cache
    def R(i,j,k,l):
        return G(i,l,j).D(k)-G(i,k,j).D(l)+sum(
            G(i,k,a)*G(a,l,j)-G(i,l,a)*G(a,k,j) for a in I)
    ric={(i,j):sum(R(k,i,k,j) for k in I) for i,j in g}
    scal=sum(ric[i,j]*v[i,j] for i,j in nz)
    if scal+h2-Q(1,2)*L*L*H+2: raise ValueError('seed curvature')
    S={ij:Q(1,2)*ric[ij]-Q(1,12)*scal*g[ij] for ij in g}
    @cache
    def C(i,j,k,l):
        return (sum(g[i,a]*R(a,j,k,l) for a in I)
            -g[i,k]*S[j,l]+g[i,l]*S[j,k]+g[j,k]*S[i,l]-g[j,l]*S[i,k])
    def raise_all(data,rank):
        for i in range(rank):
            data={key:sum(v[key[i],j]*data[key[:i]+(j,)+key[i+1:]] for j in I) for key in data}
        return data
    def physical_ricci(i,j):
        return (O*O*ric[i,j]-2*O*(O.D(i).D(j)-G(3,i,j)*o1)
            +4*O.D(i)*O.D(j)-g[i,j]*(O*(H*o2+h1*o1)+H*o1*o1))
    if variable:
        weyl={k:C(*k) for k in product(I,repeat=4)}
        cw=sum(weyl[k]*x for k,x in raise_all(weyl,4).items())
        D=h2+2-2*L*L*H
        if cw-Q(1,3)*D*D+3*L*L*h1*h1: raise ValueError('Weyl density')
        rv={k:physical_ricci(*k).by(6).by(6) for k in g}
        scalar=sum(rv[k]*v[k] for k in nz)
        euler=cw-2*sum(rv[k]*x for k,x in raise_all(rv,2).items())+Q(2,3)*scalar*scalar
        part=Poly({k:y for k,y in euler.items() if k[10]})
        flux=L*L*(3*H*h1+2*H*H*o1.by(6))
        if part+flux.D(3): raise ValueError('Euler variation')
        print('Twist-dependent curvature, Weyl density and Euler boundary term passed')
        return
    EM=mat([[0,-E,0,2*w*P],[E,0,0,0],[0,0,0,-P],[-2*w*P,0,P,0]])
    upEM=raise_all(EM,2)
    for i in I:
        if sum(upEM[j,i].D(j) for j in I): raise ValueError('Maxwell')
        for j,k in g:
            if EM[i,j].D(k)+EM[j,k].D(i)+EM[k,i].D(j): raise ValueError('Bianchi')
    em2=sum(EM[k]*upEM[k] for k in g)
    if em2-2*(P*P-E*E): raise ValueError('electromagnetic density')
    def divergence(tensor):
        @cache
        def div(*idx):
            out=Poly()
            for a,b in nz:
                u=idx+(b,)
                val=tensor(*u).D(a)
                for m,k in enumerate(u):
                    for j in I:
                        if G(j,a,k): val-=G(j,a,k)*tensor(*u[:m],j,*u[m+1:])
                out+=v[a,b]*val
            return out
        return div
    div=divergence(C)
    # First divergence has indices i,c,j. Second contracts c.
    div2=divergence(lambda i,j,c:div(i,c,j))
    up={(i,j):sum(v[i,k]*v[j,l]*ric[k,l] for k,l in g) for i,j in g}
    T=6*(H*o2+h1*o1)+O*(h2-2*H+2)
    B=h4+20*h2-16+64*H+3*(O*o2-2*o1*o1-O*O)
    A=3*(O*o1*h1+3*o1*o1*H+O*O*(1-H))+h3*h1-Q(1,2)*h2*h2+10*h1*h1+32*H*H-16*H+2
    if A.D(3)-h1*B-3*o1*T: raise ValueError('first integral')
    trace=Poly()
    rows={}
    for i,j in g:
        bach=div2(i,j)+Q(1,2)*sum(up[a,b]*C(i,a,j,b) for a,b in g)
        trace+=v[i,j]*bach
        # O^2 Ricci[O^2 g] by the four-dimensional conformal transformation.
        rr=physical_ricci(i,j)
        res=rr-4*bach
        b=res.coeff(5)
        a=res.coeff(4).by(2)
        t=Q(1,6)*(res-b*B-a*A).coeff(8).by(1)
        if any(k[2]<0 for q in (a,b,t) for k in q): raise ValueError('equator division')
        if res-b*B-a*A-t*T: raise ValueError(('field equation',i,j))
        stress=2*sum(EM[i,c]*EM[j,d]*v[c,d] for c,d in nz)-Q(1,2)*g[i,j]*em2
        if stress-3*a*(E*E+P*P): raise ValueError(('stress tensor',i,j))
        rows[i,j]=(a,b,t)
    if trace: raise ValueError('trace Bach')
    # Exhibit a nonzero minor of the coefficient map for H,O positive.
    a,b,c=rows[0,1]
    d,e,f=rows[2,2]
    g1,h,k=rows[3,3]
    minor=a*(e*k-f*h)-b*(d*k-f*g1)+c*(d*h-e*g1)
    if minor-Q(1,9)*H*O: raise ValueError(('rank',minor))
    print('BACH 16/16, first integral, trace, full rank, Maxwell and stress passed')
def check():
    compute(False)
    compute(True)
if __name__=='__main__': check()
