"""Frame Koszul -> projections with plain derivatives and Sylvester determinants."""
from sympy import *
from itertools import product,combinations
def ok(x):
    v=cancel(x)
    assert v==0,factor(v)
def num(x):return cancel(x).as_numer_denom()[0]
r=range(4)
p,v,w,t,z,A,s,h=symbols('p v w t z A s h')
K=[p,v,w];N=list(symbols('N1:4'));dK=list(symbols('kdot1:4'))
H=[k-n+sum(N)/2 for k,n in zip(K,N)]
dN=[n*(2*u-sum(H)) for n,u in zip(N,H)]
def lie(x,y):return sum(diff(x,a)*b for a,b in y.items())
flow=dict(zip(K+N,dK+dN))
def C(i,j,k):
    if i==0:return -H[j-1]*int(k==j and j!=0)
    if j==0:return -C(j,i,k)
    return -N[k-1]*LeviCivita(i,j,k) if k else 0
G=[Matrix(4,4,lambda a,b:(C(i,b,a)-C(b,a,i)+C(a,i,b))/2) for i in r]
def dG(i,j):return G[j].applyfunc(lambda q:lie(q,flow)) if i==0 else zeros(4)
R={(i,j):(dG(i,j)-dG(j,i)+G[i]*G[j]-G[j]*G[i]-sum((C(i,j,k)*G[k] for k in r),zeros(4))).applyfunc(expand) for i,j in product(r,r)}
Ric=Matrix(4,4,lambda i,j:sum(R[a,j][a,i] for a in r))
L=[K[i]*N[i]+K[i-1]*K[i-2] for i in range(3)]
for i in range(3):
    a,b,c=i+1,(i+1)%3+1,(i+2)%3+1
    for j,k in combinations(r,2):
        ok(R[j,k][a,0]-R[j,k][b,c]-(dK[i]+K[i]*H[i])*int((j,k)==(0,a))-L[i]*(int((j,k)==(b,c))-int((j,k)==(c,b))))
# solve full spatial Ricci equations, compare on constraint
sol=solve([Ric[i,i] for i in [1,2,3]],dK)
for i,k in enumerate(K):
    flow[k]=L[i]-k*H[i]
    ok(rem(expand(sol[dK[i]]-flow[k]),sum(L),N[0]))
ok(lie(sum(L),flow))
for q in Ric:ok(rem(q.subs(sol),sum(L),N[0]))
print('Koszul curvature, spatial vacuum evolution modulo trace, trace conservation OK')
# dF from noncoordinate brackets, no homogeneity condition on the field
u,x,y,g,dk=symbols('u x y g dk')
B=zeros(4)
for i,val in enumerate([0,1,h]):
    for a,b in [(0,i+1),((i+1)%3+1,(i+2)%3+1)]:B[a,b]=val;B[b,a]=-val
def d(a,b,c):
    return [u,x,y,g][a]*B[b,c]+int(a==0)*dk*diff(B[b,c],h)-sum(C(a,b,j)*B[j,c] for j in r)
eq=[expand(d(a,b,c)+d(b,c,a)+d(c,a,b)) for a,b,c in combinations(r,3)]
print('Maxwell equations',eq)
AA=L[1]-L[0];BB=L[2]-L[0];D=lambda f:lie(f,flow)
eig=[-(1+z)*A/3,(2-z)*A/3,(2*z-1)*A/3]
Ns={N[i]:(eig[i]-K[i-1]*K[i-2])/K[i] for i in range(3)}
def new(f):return cancel(expand(f).subs(Ns))
rate=new(D(AA))/A
Z=cancel(new(D(BB))/A-z*rate)
V={k:new(flow[k]) for k in K};V.update({A:rate*A,z:Z})
G0=w-p-z*z*(v-p)
xx=solve(eq,[u,x,y,g],dict=True)[0][x].subs(dk,h*Z/(2*z))
ok(rem(num(xx+h*G0/(2*z*(1-z))),h**2+z,h))
# Kasner, flat spatial sections. Direct rational sweep and general gap.
a,b,c,q=symbols('a b c q')
ok((b*(1-b)-a*(1-a)-(b-a)*c).subs(c,1-a-b))
ok(((1+h*h)*(a+b-q)-(b-c)).subs(q,(h*h*(a+b)+a+c)/(1+h*h)))
count=0
for k in range(-512,513):
    U=Rational(k,17);den=1+U+U*U
    ex=[-U/den,(1+U)/den,U*(1+U)/den]
    assert sum(ex)==sum(i*i for i in ex)==1
    el=[i*(1-i) for i in ex]
    if len(set(el))!=3:continue
    for i in range(3):
        a,b,c=ex[i:]+ex[:i]
        lam=-(c-a)*b/((b-a)*c)
        qq=(lam*(a+b)+a+c)/(1+lam)
        assert lam*(a-1)**2*(a+b-qq)**2!=0
        count+=1
assert count==3063
print('Kasner exact rational axis cases',count)
# Determinant implementation independent of polynomial resultant()
def detres(f,g,X):
    a,b=[Poly(e,X).all_coeffs() for e in [f,g]]
    l,m=len(a)-1,len(b)-1
    rows=[[0]*i+a+[0]*(m-1-i) for i in range(m)]+[[0]*i+b+[0]*(l-1-i) for i in range(l)]
    return Matrix(rows).det(method='domain-ge')
def project(f,vars,vec):return num(sum(diff(f,a)*b for a,b in zip(vars,vec)))
def norm(f,mp):return cancel(f.subs(mp))
# N1 nonzero: differentiate G with original flow, no weighted T
M={v:p+s,w:p+z*z*s}
ok(norm(lie(G0,V),M)+2*z*(z-1)*(A+3*z*(z+1)*s*s))
ok(norm(Z,M)-2*z*(z-1)*(z+1)*s)
slope=V[v]-V[p]
U=-3*z*(z+1)
M={v:p+1,w:p+z*z,A:U}
E=num(norm(diff(U,z)*Z-V[A]+2*U*slope,M))
E1=project(E,[p,z],[norm(V[p]-p*slope,M),norm(Z,M)])
R1=detres(E,E1,p)
assert R1!=0 and R1.free_symbols=={z}
print('N1 nonzero determinant',factor(R1))
print('z=3',R1.subs(z,3))
# N1=0: x is proportional to G/(sqrt(z)*(1-z)); multiply out with no division by G
M={v:1,w:t,A:-3*t/(1+z)}
H0=new(H[0])
f=num(norm(2*z*(1-z)*(lie(G0,V)+H0*G0)+(3*z-1)*Z*G0,M))
# Derive normalized closure independently by differentiating the solved Maxwell ratio.
# Divide xx by h, impose h^2=-z, and restore the log h derivative.
ratio=cancel(cancel(xx/h).subs(h**2,-z))
ok(ratio+G0/(2*z*(1-z)))
direct=norm(lie(ratio,V)+(Z/(2*z)+H0)*ratio,M)
ok(f-num(norm(-4*z**2*(1-z)**2,M)*direct))
P,T,W=[norm(e,M) for e in [V[p]-p*V[v],V[w]-t*V[v],Z]]
jet=lambda q:project(q,[p,t,z],[P,T,W])
f1=jet(f);f2=jet(f1)
B,C=[detres(f,k,p) for k in [f1,f2]]
print('degrees',[(degree(k,t),degree(k,z)) for k in (B,C)])
for value in [2,3]:
    a,b=B.subs(z,value),C.subs(z,value)
    assert degree(a,t)==degree(B,t)==6 and degree(b,t)==degree(C,t)==10
    R0=detres(a,b,t)
    assert R0!=0
    print('N1 zero z=',value,'det',R0)
# Constant z: independent final determinant
pp=solve(W,p)[0]
aa,bb=[num(k.subs(p,pp)) for k in [f,jet(W)]]
print('constant z',pp,factor(aa),factor(bb))
rc=factor(detres(aa,bb,t))
print('constant ratio resultant',rc)
ok(rc-576*z**6*(z-1)**4*(z+1)**4)
print('PASS')
