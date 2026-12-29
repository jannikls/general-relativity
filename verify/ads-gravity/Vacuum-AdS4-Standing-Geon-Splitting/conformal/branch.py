if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from radial import *
def bdry(u,p):
    return sum((L(X**h*v,-h) for (b,i,h,_,_,_),v in u.terms().items() if b==p),zero)
def fast(l,m,f,v):
    a,b,d,e=v
    H=rw(l,m,f,'p',v)
    if l==0:return H
    F=-bdry(d,1)*Q(1,2)
    E=-sum((L(X**h*v)*Q(i,2) for (b,i,h,_,_,_),v in e.terms().items() if b==0),zero)
    G=(E+3*f*F)*Q(1,3)
    J=F*Q(1,3)
    y=L(Y(l,m),j=f,k=m)
    U=[G*c*c*c*L(1,l)*y,F*c*c*L(1,l+1)*y,J*c*c*c*L(1,l)*w*y.deriv(2),-J*c*c*c*L(1,l)*iw*y.deriv(3)]
    def der(a,b):return U[a].deriv(b)*(3 if b==0 else 1)
    for i,j in ij:
        H[i,j]=(H[i,j]+der(i,j)*bg[i,i]+der(j,i)*bg[j,j]+
            (bg[i,j]*2*s*F*c*L(1,l+1)*y+bg[i,j].deriv(1)*U[1]+bg[i,j].deriv(2)*U[2] if i==j else zero)).red(True)
    return H
def seed(mode):
    v,_=solve(2,1,'p',1,[],height=0,top=6,low=0,free=True)
    # coefficients in (frequency, m, amplitude)
    return plus(*(scale(fast(2,m,f,[a*f if i==3 else a for i,a in enumerate(v)]),r) for f,m,r in mode))
A=[(f,0,Q(1)) for f in [-1,1]]
B=[(f,m,Q(1,6)) for f,m in product([-1,1],[-2,2])]
D=[(f,m,f*r) for f,m,r in B]
def build(hs,verbose=False):
    n=len(hs)+1
    F=ein(hs,n)[0][n]
    proj=project(F)
    extra={}
    if n==3:
        extra=project(ein([hs[0]],3,om2=1)[0][3])
        base=project(ein([hs[0]],3)[0][3])
        extra={k:[a-b for a,b in zip(u,base[k])] for k,u in extra.items() if k in base}
    parts=[];freq={}
    for l,m,f,p in sorted(proj):
        k=l,m,f,p
        if verbose:print('at',k,flush=True)
        rhs=proj[k]
        ex=[extra[k]] if n==3 and l==2 and abs(f)==1 and p=='p' and k in extra else []
        v,q=solve(l,f,p,n,rhs,ex,height=n-1,top=8*n,low=-l-5)
        if verbose:print(v,q,flush=True)
        if q:freq[k]=q[0]
        parts.append(fast(l,m,f,v) if n==2 and p=='p' else rw(l,m,f,p,v))
    return plus(*parts),freq
def check(hs,om2=0):
    F=ein(hs,len(hs),om2=om2)[0]
    for i,h in enumerate(F):
        for k,r in h.items():
            if r:raise ValueError((i,k,str(r)[:300]))
if __name__=='__main__':
    h=seed(A)
    check([h])
    b,_=build([h],True)
    check([h,b])
    d,q=build([h,b],True)
    print(q)
    check([h,b,d],next(iter(q.values())))
