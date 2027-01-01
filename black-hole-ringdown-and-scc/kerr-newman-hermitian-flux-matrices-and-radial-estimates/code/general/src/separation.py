"""Audit of the integrating factor in arXiv:2609.33661, Eqs. (4)-(8)."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from exact import *
# u=cos(theta), s=sin(theta), d=sqrt(Delta_M); use the full mass M.
dm = r**2-2*M*r+a**2+q
p = Z(r,a*u)
pc = p.bar()
D0 = M**2-q
X = [[Z(Q*(d+a*s))/p,-I*(M-Z(q)/p)],
     [I*(M-Z(q)/pc),Z(Q*(d-a*s))/pc]]
A = [[0,-I*Q*pc/(p*p)],[I*Q*p/(pc*pc),0]]
assert A==dagger(A)
def reduce(f):
    g=f.n
    for j,e in [(7,(1-u**2).n),(8,dm.n)]:
        out=ctxp.constant(0)
        for k,v in g.terms():
            t=list(k)
            t[j]%=2
            out+=ctxp.from_dict({tuple(t):v})*e**(k[j]//2)
        g=out
    return g==0
def verify(mat):
    for row in mat:
        for x in row:
            assert reduce(Z(x).x) and reduce(Z(x).y)
def diffop(B,sgn):
    return add(scale(d,deriv(B)),scale(r-M,deriv(B,"d")),
               scale(sgn*I*u,deriv(B,"s")),scale(-sgn*I*s,deriv(B,"u")))
verify(add(mul(adj(X),X),diag(D0)))
Y=scale(-1/D0,adj(dagger(X)))
verify(add(diffop(X,-1),scale(-1,mul(A,X))))
verify(add(diffop(Y,1),mul(A,Y)))
print("PASS det X=Q^2-M^2, A*=A, both transport equations")
for e in [-1,1]:
    K0=a*m-w*(r**2+a**2)
    bh= -e*(m/s-a*w*s)-3*u/(2*s)+3*I*a*s/pc
    c=(I*e*K0/d**2+Z(3)/pc-3*(r-M)/(2*d**2))*d
    B=scale(I,[[bh,3*(M*p-q)/(Q*p)],[3*Q*p/(pc*pc),-bh]])
    R0=3*(r-M)/(2*d)-I*e*d*(K0/d**2-2*w*q/D0)
    Rfirst=Z(-e*2*w*Q*(M*r-q)/D0,3*M/(2*Q))
    T0=3*u/(2*s)+e*(m/s-a*w*(M**2+q)*s/D0)
    T1=-e*2*a*w*M*Q*u/D0-3*M/(2*Q)
    R=[[R0,Rfirst],[-Rfirst,R0]]
    T=[[T0,T1],[T1,-T0]]
    result=add(R,scale(I,T))
    # Multiply (7) by X on left and X* on right, avoiding rational inverses.
    verify(add(mul(mul(X,result),dagger(X)),scale(D0,add(diag(c),scale(-1,B)))))
    assert adj(result)==add([list(row) for row in zip(*R)],scale(-I,T))
    verify(add(mul(mul(dagger(X),add(diag(c),B)),X),scale(D0,adj(result))))
    print("PASS chiral split R+i Theta and adjugate, sign",e)
print("PASS general M, m, omega; d^2=Delta_M and sin^2+cos^2=1")
