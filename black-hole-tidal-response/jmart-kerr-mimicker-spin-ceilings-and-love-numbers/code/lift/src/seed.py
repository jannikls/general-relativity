"""Exact coefficient and bolt-path extraction from rational input polynomials."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
import json,sys,os
from functools import lru_cache
from sympy.integrals.rationaltools import ratint_ratpart
from pathlib import Path
base=Path(__file__).resolve().parents[1]/'data'
x,c,h=s.symbols('x c h')
I=s.eye(8); perm=[3,4,5,0,1,2,7,6]; L=I[perm,:]; E=s.diag(-1,1,1,-1,1,1,-1,-1)
def clean(A): return A.applyfunc(s.cancel)
def sen(v,t,kind=-1,a=0,b=0):
    # Differential along the off-diagonal Maxwell variables, h^2=0.
    G=s.diag(-1,1,v); B=s.zeros(3); p=s.zeros(6,1); p[5]=t
    if kind>=0:
        k=kind%2
        if kind<2:G[k,2]=G[2,k]=a*h
        else:B[k,2]=a*h;B[2,k]=-a*h
        p[[3,4,0,1][kind]]=b*h
    gi=s.diag(-1,1,1/v); gi=gi-gi*(G-s.diag(-1,1,v))*gi
    M=gi.row_join(-gi*B).col_join((B*gi).row_join(G))
    lp=L[:6,:6]*p
    A=s.zeros(8); A[:6,:6]=M-p*p.T/v; A[:6,6]=p/v; A[:6,7]=M*lp
    A[6,6]=-1/v; A[7,7]=-v+(lp.T*M*lp)[0]
    A[6:,:6]=A[:6,6:].T
    return A
U,V=s.symbols("U V")
def bg(U,V,P=3,T=-1):
    a=1-2*P/(U+P); b=1-2*T/(V+T)
    return clean(sen((a+b)/2,(a-b)/2))
raw=bg(U,V)
M=raw.subs({U:x+2*c,V:x-2*c})
dM=[clean(raw.diff(t)).subs({U:x+2*c,V:x-2*c}) for t in (U,V)]
v=1-3/(x+2*c+3)+1/(x-2*c-1); t=-3/(x+2*c+3)-1/(x-2*c-1)
def unit(i,j):return I[:,i]*I[j,:]
def diag(*a):return s.diag(*a)
CG=[diag(1,0,0,-1,0,0,0,0),diag(0,-1,0,0,1,0,0,0),
 -unit(0,1)+unit(1,0)-unit(3,4)+unit(4,3),-unit(0,4)+unit(1,3)-unit(3,1)+unit(4,0),
 diag(0,0,1,0,0,-1,-1,1),unit(2,6)+unit(5,7)-unit(6,2)-unit(7,5)]
@lru_cache(None)
def mx(k):
    return [clean(sen(v,t,k,a,b).diff(h).subs(h,0)/((x+2*c+3)*(x-2*c-1))) for a,b in [(1,0),(0,1)]]
def field(m,j,l,branch=1):
    # Strip common sin(theta)^|m| and exp(i m phi).
    w=((x-1)/(x+1))**(m*branch)
    if j<10:
        k=(j-2)//2
        fn=('s2' if j<2 else str(k)) if m==2 else 'm%d'%m+('s2' if j<2 else 's1%d'%k)
        label=('up','um')[j] if j<2 and m else 'ab'[j%2]+('' if m==2 else str(l))
        tab=json.loads((base/('seed_'+fn+'.json')).read_text())[label]
        A=dM if j<2 else mx(k)
        D=s.zeros(8)
        for q in (0,1):
            N=sum(s.Rational(z)*x**a*c**b for g,i,a,b,z in tab if g==branch and i==q)
            D+=N*A[q]
    else:
        if m==2:f=branch*(x*x+4*branch*x+5)
        if m==1:f=(x+1)**2*c if l==2 else x+2
        if m==0:f=(3*x*x-1)*(3*c*c-1)/6 if l==2 else x*c
        D=M*CG[j-10]*f
    return clean(D*w)
def pair(m,j,l):
    D=field(m,j,l)
    if m==2 or (m==1 and j<2):
        N=-field(m,j,l,-1)
    else:
        N=(-1)**(m+1)*E*L*D.xreplace({x:-x,c:-c})*L*E
    return clean((D+N)/2),clean((D-N)/2)
@lru_cache(None)
def coeff(t):
    if not t:return {}
    a,b=s.fraction(s.cancel(t)); a=s.Poly(a,x); b=s.Poly(b,x)
    g=a.degree()-b.degree(); out={}
    for i in range(g,-4,-1):
        out[i]=s.cancel((a.nth(i+b.degree())-sum(b.nth(b.degree()-k)*out[i+k] for k in range(1,min(g-i,b.degree())+1)))/b.LC()) if i+b.degree()>=0 else s.cancel(-sum(b.nth(b.degree()-k)*out[i+k] for k in range(1,min(g-i,b.degree())+1))/b.LC())
    return out
def projection(A,n,m,l):
    def one(a):
        u=coeff(a).get(n,s.Integer(0))
        if m==2:return u.subs(c,0)
        if m==1:return s.expand(u).coeff(c,l-1)
        p=s.Poly(u,c)
        if l==2:return p.nth(2)*2/3
        if l==1:return sum(t*3/(i+2) for (i,),t in p.terms() if i%2)
        return sum(t/(i+1) for (i,),t in p.terms() if not i%2)
    return E*A.applyfunc(one)
def current(A):return [clean(L*A*L*A.diff(z)) for z in (x,c)]
J=current(M)
def variation(D):
    return [clean(L*D*L*M.diff(z)+L*M*L*D.diff(z)) for z in (x,c)]
@lru_cache(None)
def integ(t,var,lo,hi):
    if not t:return s.S.Zero
    # Rational primitive, fail on any nonzero logarithmic remainder.
    p,q=map(lambda a:s.Poly(a,var),s.fraction(s.cancel(t)))
    u,r=p.div(q); T=u.integrate().as_expr()
    if not r.is_zero:
        F,G=ratint_ratpart(r,q,var)
        assert not G,(t,G)
        T+=F
    assert s.cancel(s.diff(T,var)-t)==0
    return s.cancel(T.subs(var,hi)-T.subs(var,lo))
def path(K):
    a,b=K
    f=lambda y:integ(y.subs(x,2),c,1,0)
    g=lambda y:integ(y.subs(c,0),x,2,1)
    u=lambda y:integ(y.subs(x,2),c,1,-1)
    return b.applyfunc(f)+a.applyfunc(g),b.applyfunc(u)
dx=x*x-1; dc=1-c*c
def flux(j):return path((-dc*j[1],dx*j[0]))
def cone(j):
    tr=lambda a,b:s.cancel((a*b).trace())
    T=dx*tr(j[0],J[0])-dc*tr(j[1],J[1])
    W=tr(j[0],J[1])+tr(j[1],J[0])
    a=s.cancel(dc*(x*T-c*dx*W)/(8*(x*x-c*c)))
    b=s.cancel(dx*(c*T+x*dc*W)/(8*(x*x-c*c)))
    return path((s.Matrix([a]),s.Matrix([b])))
def encode(A):return [[i,j,str(A[i,j])] for i in range(A.rows) for j in range(A.cols) if A[i,j]]
def run(m,j,l):
    T,R=pair(m,j,l)
    rows=[projection(T,2,m,2)]
    if m<2:rows+=[projection(T,1,m,1)]
    if m:
        rows+=[projection(R,-2,m,1),projection(R,-3,m,2)]
        if m==1 and j<2:print('spin2 m1 response',j,encode(rows[-1]),encode(rows[-2]),flush=True)
    else:
        rows+=[projection(T,0,m,0)]
        jv=variation(T)
        assert clean((dx*jv[0]).diff(x)+(dc*jv[1]).diff(c))==s.zeros(8)
        rows+=list(flux(jv))+list(cone(jv))
    return list(map(encode,rows))
def background():
    out=list(flux(J))
    for scale,alpha in [(1,0),(0,1)]:
        cd=-3*scale+2*alpha
        a=2+h*(alpha-2*cd); p=1+h*(scale-cd)
        D=clean(bg(x+a*c,x-a*c,3*p,-p).diff(h).subs(h,0))
        jv=variation(D)
        out+=list(flux([K+cd*B for K,B in zip(jv,J)]))
    return list(map(encode,out))
if __name__=='__main__':
    m=int(sys.argv[1]); z={}
    if m==0:z["bg"]=background()
    for l in ([2] if m==2 else [2,1]):
        for j in range(2 if (m,l)==(1,1) else 0,16):
            print(m,j,l,flush=True)
            z[str(j)+','+str(l)]=run(m,j,l)
    (base/('coef%d.json'%m)).write_text(json.dumps(z,indent=1)+'\n')
