if not __debug__: raise SystemExit(90)
"""Independent Cartan frame, vacuum commutator and local Weyl scaling checks."""
from sympy import symbols, expand, cancel, diff, Rational as Q, prod, LeviCivita, Matrix, diag
from itertools import product, combinations
r=range(4); W=list(combinations(r,2)); I=list(product(r,repeat=4))
eta=[-1,1,1,1]
def weyl(E,B):
    # bivectors 01,02,03,23,31,12
    block=E.row_join(B).col_join(B.row_join(-E))
    def coord(a,b):
        if a==b: return 0,0
        if a*b==0: return a+b-1,1 if a==0 else -1
        return 8-a-b,LeviCivita(a,b,6-a-b)
    def val(a,b,c,d):
        i,s=coord(a,b); j,t=coord(c,d)
        return s*t*block[i,j]
    C={k:val(*k) for k in I}
    assert all(sum(eta[i]*C[i,a,i,b] for i in r)==0 for a,b in product(r,repeat=2))
    return C
def ip(C,D):
    return sum(prod(eta[i] for i in k)*C[k]*D[k] for k in I)
def mixed(C):
    return Matrix([[eta[a]*eta[b]*C[a,b,c,d] for c,d in W] for a,b in W])
def shift(k,p,j): return k[:p]+(j,)+k[p+1:]
def electric(p):
    t=symbols('t',positive=True)
    H=[a/t for a in p]
    assert sum(p)==sum(a*a for a in p)==1
    E=diag(*[-diff(h,t)-h*h for h in H])
    C=weyl(E,diag(0,0,0))
    assert all(C[i,j,i,j]==H[i-1]*H[j-1] for i,j in W if i)
    def boost(A,i):
        return {k:sum(A[shift(k,j,i-a)] for j,a in enumerate(k) if a in (0,i)) for k in I}
    box={k:-diff(v,t,2)-sum(H)*diff(v,t) for k,v in C.items()}
    for i,h in enumerate(H,1):
        sq=boost(boost(C,i),i)
        for k in I: box[k]+=h**2*sq[k]
    y=ip(C,C)
    v=cancel(ip(C,box)/(8*(mixed(C)**3).trace())); w=cancel(ip(box,box)/y**2)
    assert v==-3 and w==Q(3,4)
    print('Kasner',p,'C.BoxC/C3',v,'BoxC.BoxC/Y^2',w)
for a in [2,3,5]:
    electric([Q(i,a*a+a+1) for i in [-a,a+1,a*(a+1)]])
# All algebraic vacuum Weyl tensors, independent real electric and magnetic parts
def tf(name):
    x,y,a,b,c=symbols(name+'0:5')
    return Matrix([[x,a,b],[a,y,c],[b,c,-x-y]])
C=weyl(tf('e'),tf('b'))
def bracket(e,a,k):
    return sum(eta[e]*eta[j]*C[j,i,e,a]*C[shift(k,p,j)]
               for p,i in enumerate(k) for j in r if C[j,i,e,a] and C[shift(k,p,j)])
def box(a,b,c,d):
    return sum(bracket(e,a,(b,e,c,d))+bracket(e,b,(e,a,c,d)) for e in r)
# antisymmetric in each pair
B={k:box(*k) for k in I if k[0]<k[1] and k[2]<k[3]}
lhs=4*sum(prod(eta[i] for i in k)*C[k]*B[k] for k in B)
rhs=8*(mixed(C)**3).trace()
assert expand(lhs+3*rhs)==0 and expand(rhs)!=0
print('10 independent Weyl entries, contracted double Bianchi commutator + 3 tr(C^3) identically zero')

# diagonal metric in proper time with lapse N and three length factors a_i
t=symbols('t',positive=True)
def homogeneous(N,aa):
    def D(f): return cancel(diff(f,t)/N)
    h=[D(x)/x for x in aa]; H=sum(h)
    A=[cancel(-D(x)-x*x) for x in h]
    Ric=[cancel(D(x)+x*H) for x in h]; R=cancel(sum(Ric)-sum(A))
    E=[cancel(a+(b-sum(A))/2-R/6) for a,b in zip(A,Ric)]
    assert cancel(sum(E))==0
    Y=cancel(8*sum(a*a for a in E))
    QY=-D(Y)**2; box=-D(D(Y))-H*D(Y)
    base=cancel(Y**2*R-Q(3,2)*Y*box)
    return Y,base,cancel(base+Q(9,8)*QY)
A=[1+t,1/(1+t),1+t*t]; O=2+t
Y,F,G=homogeneous(1,A); y,f,g=homogeneous(O,[O*x for x in A])
assert cancel(y*O**4-Y)==cancel(g*O**10-G)==0 and cancel(f*O**10-F)!=0 and G!=0
print('rational metric identity all t, weights 4,10. Missing 9/8 control fails')
c,i,w=symbols('c i w')
for w0 in (4,10,22,46):
    U=1+c*i
    assert cancel(diff(i/U**w0,i)*U**(w0+1)-(1+(1-w0)*c*i))==0
    assert cancel((1-w0*c*i/U).subs(i,1/(c*(w0-1))))==0
print('regular inverse derivative and singular point w=4,10,22,46 OK')
print('GEOMETRY PASS')
