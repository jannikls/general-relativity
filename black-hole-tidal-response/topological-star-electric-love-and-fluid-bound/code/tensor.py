"""Independent static tensor test in spherical Regge-Wheeler gauge."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sympy as S
from itertools import product
from functools import lru_cache
import sys
x,c,X,L=S.symbols('x c X L')
r=x+X
D=x*x-1
J=1-c*c
H=X*X-1
f=(x+1)/r
g=(x-1)/r
k=3*H/4
Z=range(5)
pairs=list(product(Z,repeat=2))
trip=list(product(Z,repeat=3))
diag=[-f,g,r**2/D,r**2/J,r**2*J]
def d(a,i):
    if i==2:return S.diff(a,x)
    if i==3:return S.diff(a,c)
    return 0
def can(a): return S.cancel(S.together(a)) if a!=0 else S.S.Zero
G={(i,j,h): can(((d(diag[i],j) if i==h else 0)+(d(diag[i],h) if i==j else 0)-(d(diag[j],i) if j==h else 0))/(2*diag[i])) for i,j,h in trip}
F=S.zeros(5)
F[3,4]=-1
F[4,3]=1
B=S.diag(*diag)
I=S.diag(*[1/a for a in diag])
def ric(A,i,j):
    return sum(d(A[u,i,j],u)-d(A[u,i,u],j) for u in Z)
def quad(A,C,i,j):
    return sum(A[u,u,v]*C[v,i,j]-A[u,i,v]*C[v,u,j] for u,v in pairs)
def div(T,i):
    return sum(d(T[j,i],j) for j in Z)
T=F*I*F.T
tr=S.trace(I*T)
assert all(can(ric(G,i,j)+quad(G,G,i,j)-2*k*(T[i,j]-B[i,j]*tr/6))==0 for i,j in pairs)
assert all(can(div(r**2*I*F*I,i))==0 for i in Z)
print("background 25+5 OK",flush=True)
Y=S.Function('Y')(c)
R=S.Function('R')(x)
W=S.Function('W')(x)
V=S.Function('V')(x)
C=S.Function('C')(x)
def subjets(fun,z,ff,n):
    out={}
    for i in range(2,n+1):
        out[fun.diff(z,i)]=ff
        ff=can(ff.diff(z).xreplace(out))
    return out
ang=subjets(Y,c,(2*c*Y.diff(c)-L*Y)/J,3)
rad=subjets(R,x,(L*R-2*x*R.diff(x))/D,5)
def test(h,A,subs,name):
    F1=S.Matrix(5,5,lambda i,j:d(A[j],i)-d(A[i],j))
    I1=-I*h*I
    # Palatini variation in the coordinate basis
    U={(u,i,j): (d(h[u,i],j)+d(h[u,j],i)-d(h[i,j],u)-2*sum(h[u,v]*G[v,i,j] for v in Z))/(2*diag[u]) for u,i,j in trip}
    T1=F1*I*F.T+F*I1*F.T+F*I*F1.T
    tr1=S.trace(I1*T+I*T1)
    E=S.Matrix(5,5,lambda i,j:ric(U,i,j)+quad(U,G,i,j)+quad(G,U,i,j))-2*k*(T1-h*tr/6-B*tr1/6)
    M=r**2*(I1*F*I+I*F1*I+I*F*I1+S.trace(I*h)*I*F*I/2)
    for i,j in pairs+[(5,j) for j in Z]:
        expr=E[i,j] if i<5 else div(M,j)
        val=can(S.sympify(expr).xreplace(ang).xreplace(subs))
        if val!=0:
            print("FAIL",name,i,j,S.factor(val),flush=True)
            raise AssertionError
    print(name,'25 Einstein + 5 Maxwell OK',flush=True)
# (delta d,delta s,K,delta A_phi/[(1-c²) Y_c])
def basis(p,l):
    dp=p.diff(x)
    u=l*p-2*x*dp
    return {'flat':(-3*p,-(X*x+1)*p/r,0,-D*dp/l),
            'normal':(0,H*D*dp/r,0,(X*x+1)*p-X*D*dp/l),
            'gravity':(u,-(X*x+1)*u/r,2*dp,-(D*u.diff(x)-4*dp)/l)}
def even(name,d0,s0,K,A):
    h=S.diag(*[a*Y*e for a,e in zip(diag,[s0+d0,s0-d0,-2*s0,2*(K-s0),2*(K-s0)])])
    test(h,[0,0,0,0,A*J*Y.diff(c)],rad,name)
if sys.argv[1]=='electric':
    for name,args in basis(R,L).items(): even(name,*args)
    for j in range(2,6):
        p=S.legendre(j,x)
        for name,(d0,s0,K,A) in basis(p,j*(j+1)).items():
            assert can((3*s0-d0).subs(x,1))==0
            for entry in [d0,r*s0,K,A]: S.Poly(can(entry),x)
            print(j,name,"d, r*s, K, A:",*[S.factor(a) for a in [d0,r*s0,K,A]],"conicity OK",flush=True)
            # Direct specialization, independent of the radial and angular jet eliminations
            h=S.diag(*[a*S.legendre(j,c)*e for a,e in zip(diag,[s0+d0,s0-d0,-2*s0,2*(K-s0),2*(K-s0)])])
            test(h,[0,0,0,0,A*J*S.legendre(j,c).diff(c)],{},f'ell={j} {name}')
else:
    for i,fi,gi,sgn in [(0,f,g,-1),(1,g,f,1)]:
        h=S.zeros(5)
        h[i,4]=h[4,i]=-sgn*fi*W*J*Y.diff(c)
        A=[0]*5
        A[i]=-sgn*V*Y/(4*k)
        wp=fi**2*gi
        vp=r**2*gi
        sub={W.diff(x,2):((L*fi*W+V)/r**2-wp.diff(x)*W.diff(x))/wp,
             V.diff(x,2):(L*V/fi+3*L*H*W/r**2-vp.diff(x)*V.diff(x))/vp}
        test(h,A,sub,'axial '+str(i))
    h=S.zeros(5)
    h[0,1]=h[1,0]=g*(x+1)*R.diff(x)*Y
    test(h,[0]*5,rad,'ty')

