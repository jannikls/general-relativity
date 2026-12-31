"""First variation in coordinates (t,y,r,cos(theta),phi), Fourier derivative h.
No background files. Pickles are transient, produced only inside the scratch job.
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import sympy as S
from itertools import permutations
import pickle
from pathlib import Path
r,c,b,s,p,h,L,lam = S.symbols('r c b s p h L lam')
a,bf=1-s/r,1-b/r
R=range(5)
g=S.diag(-a,bf,1/(a*bf),r*r/(1-c*c),r*r*(1-c*c))
i=g.inv()
P=3*b*s/4
F=S.zeros(5)
F[3,4],F[4,3]=-p,p
def rat(x):
    return S.cancel(S.together(x))
def clean(x):
    n,d=rat(x).as_numer_denom()
    assert not d.has(p)
    return rat(sum(q*P**(k//2)*p**(k%2) for (k,),q in S.Poly(n,p).terms())/d)
def d(x,j,pert=False):
    if j in (2,3): return S.diff(x,(r,c)[j-2])
    return h*x if pert and j==0 else S.S.Zero
# The variation of the connection is a tensor. Traces are contracted before differentiation.
def gamma(H,J,linear):
    def lower(A,u,v,k,flag):
        return d(A[u,k],v,flag)+d(A[v,k],u,flag)-d(A[u,v],k,flag)
    return [S.Matrix(5,5,lambda u,v:rat(sum(J[j,k]*lower(g,u,v,k,False)
        for k in R if J[j,k]!=0)/2 + (i[j,j]*lower(H,u,v,j,True)/2 if linear else 0))) for j in R]
G=gamma(None,i,False)
def trace(A): return [rat(sum(A[j][u,j] for j in R)) for u in R]
U=trace(G)
def ric(A,lin):
    T=trace(A)
    def elem(u,v):
        x=sum(d(A[j][u,v],j,lin)+U[j]*A[j][u,v] for j in R)-d(T[u],v,lin)
        x-=sum(A[j][u,k]*G[k][v,j] for j in R for k in R)
        if lin:
            x+=sum(T[j]*G[j][u,v] for j in R)-sum(G[j][u,k]*A[k][v,j] for j in R for k in R)
        return rat(x)
    return S.Matrix(5,5,elem)
B=F*i*F.T
B2=(i*B).trace()
def divergence(C):
    return S.Matrix([sum(d(C[j,k],j,True) for j in R) for k in R])
def linear(H,A):
    J=-i*H*i
    f=S.Matrix(5,5,lambda u,v:d(A[v],u,True)-d(A[u],v,True))
    V=f*i*F.T+F*i*f.T+F*J*F.T
    E=ric(gamma(H,J,True),True)-2*V+(g*(i*V+J*B).trace()+H*B2)/3
    M=divergence(r**2*(J*F*i+i*F*J+i*f*i+(i*H).trace()*i*F*i/2))
    for k,j,l,u,v in permutations(R):
        if F[j,l] and f[u,v]:
            M[k]+=lam/S.sqrt(3)*S.LeviCivita(k,j,l,u,v)*F[j,l]*f[u,v]
    return E.applyfunc(clean),M.applyfunc(clean)
def odd(w,v,z,q):
    # Cleared equations with common indicial coefficient, in (w,v,z,q) order
    D=lambda f:S.diff(f,r)
    A=r-s
    C=r-b
    return S.Matrix([
        -r*r*A*C*D(D(w))-b*r*A*D(w)+(L*r*r+3*b*s-2*s*r)*w+4*r*r*v,
        -r*A*D(r*C*D(v))+L*r*r*v+L*P*w+4*lam*P*r*A*D(q),
        -r*r*A*C*D(D(z))-s*r*C*D(z)+(L*r*r+3*b*s-2*b*r)*z+4*P*r*r*q,
        -r*C*D(r*A*D(q))+L*r*r*q+L*z+4*lam*r*C*D(v)/3])
def magnetic():
    Y=S.Function('Y')(c)
    dY=(1-c*c)*S.diff(Y,c)
    fs=[S.Function(t)(r) for t in 'wvzq']
    w,v,z,q=fs
    H=S.zeros(5)
    H[0,4]=H[4,0]=p*w*dY
    H[1,4]=H[4,1]=S.sqrt(3)*z*dY
    E,M=linear(H,[v*Y,S.sqrt(3)*p*q*Y,0,0,0])
    Y2=(2*c*S.diff(Y,c)-L*Y)/(1-c*c)
    def leg(x):
        return clean(x.subs(h,0).subs(S.diff(Y,c,3),S.diff(Y2,c)).subs(S.diff(Y,c,2),Y2))
    e1,e2,e3,e4=odd(*fs)
    E[0,4]-=p*dY*e1/(2*r**4)
    E[1,4]-=S.sqrt(3)*dY*e3/(2*r**4)
    M[0]-=Y*e2/(r*(r-s))
    M[1]+=S.sqrt(3)*p*Y*e4/(r*(r-b))
    for j in R:
        for x in [M[j]]+[E[j,k] for k in range(j,5)]:
            assert leg(x)==0, S.factor(leg(x))
    print('odd: all 15+5 components, formal L, epsilon(t y r c phi)=+1 OK')
def electric():
    Y=(3*c**2-1)/2
    Z=(1-c*c)*Y.diff(c)
    V=[S.Function(name)(r) for name in ['T','B','H','N','K','A']]
    T,X,H,N,K,A=V
    Hm=S.diag(-T*g[0,0],N*g[1,1],H*g[2,2],K*g[3,3],K*g[4,4])*Y
    Hm[0,2]=Hm[2,0]=X*Y
    E,M=linear(Hm,[0,0,0,0,p*A*Z])
    assert E==E.T and not any(M[:4]) and not M[4].has(lam)
    Einstein=(E-g*(i*E).trace()/2).applyfunc(rat)
    # Euler rows for radial fields, integrated over cos(theta)
    def avg(x):
        poly=S.Poly(rat(x),c)
        return clean(sum(2*v/(k+1) for (k,),v in poly.terms() if k%2==0))
    eq=[avg(-r*r*(i*Einstein*i*Hm.diff(v)).trace()) for v in V[:-1]]
    eq+=[avg(4*p*Z*M[4])]
    coeffs=[]
    for n in (2,1,0):
        coeffs.append(S.Matrix([[S.factor(x.expand().coeff(S.diff(v,r,n))) for v in V] for x in eq]))
    Pm,Q,Rm=coeffs
    allzero=lambda x:all(rat(v)==0 for v in x)
    assert allzero(sum((m*S.Matrix(V).diff(r,n) for m,n in zip(coeffs,(2,1,0))),S.zeros(6,1))-S.Matrix(eq))
    adj=lambda m:m.T.subs(h,-h)
    assert allzero(Pm-adj(Pm)) and allzero(Q+adj(Q)-2*Pm.diff(r))
    assert allzero(Rm-adj(Rm)-(Q-Pm.diff(r)).diff(r))
    print('even: Fourier Euler matrices derived, adjoint identities OK')
    for name,m in zip('PQR',coeffs):
        for j in range(6):
            for k in range(6):
                if m[j,k]!=0: print(name,j,k,m[j,k])
    pickle.dump((V,E,M,coeffs),open('even.bin','wb'))
if __name__=='__main__':
    assert all(clean(x)==0 for x in ric(G,False)-2*B+g*B2/3)
    assert all(rat(x)==0 for x in divergence(r*r*i*F*i))
    print(S.__version__,'background OK')
    magnetic()
    electric()
