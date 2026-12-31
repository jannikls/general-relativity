"""Reconstruct local traces from sectional curvature matrices. Solve the phase and flux tests."""
import sympy as s
from itertools import product,combinations
from fractions import Fraction as F
def require(cond):
    if not cond: raise ArithmeticError
# Torus angles measured in twelfths. e^c fixes hypercharge angle, nu^c fixes the extra angle.
# The displayed hypercharges and 3(B-L) are integers.
fields=[(1,1,1,1),(-1,0,-4,-1),(-1,0,2,-1),(0,1,-3,-3),(0,0,6,3),(0,0,0,3),(0,1,3,0)]
def residues(bl,odd):
    target=[6*odd]*(6 if bl else 5)+[0]
    reps=fields if bl else fields[:5]+[fields[-1]]
    return {t for t in product(range(0,12,4),range(0,12,6),range(12),range(12) if bl else [0])
            if [sum(a*b for a,b in zip(w,t))%12 for w in reps]==target}
def add(a,b):
    return tuple((i+j)%12 for i,j in zip(a,b))
def span(vectors):
    g={(0,0,0,0)}
    for v in vectors:
        while True:
            new=g|{add(v,x) for x in g}
            if new==g: break
            g=new
    return frozenset(g)
sm=residues(False,0)
require(len(sm)==6 and not residues(False,1))
for q in sorted({span([z]) for z in sm},key=len):
    print('SM order',len(q),'kernel subgroup',sorted(q),'parity lift count 0')
K=residues(True,0)
f=(0,0,0,6)
require(len(K)==18 and {add(t,f) for t in K}==residues(True,1))
groups={span([x,y]) for x in K for y in K}
require(len(groups)==12 and all(span(list(g)+[x]) in groups for x in K for g in groups))
print('extended kernel',sorted(K))
# Coordinates chosen as actual line fluxes of nu^c, d^c_1,d^c_2,d^c_3, L_1,L_2.
def lines(X,D,E,L):
    Y=-sum(L)-2*X
    require(Y==sum(D)+X)
    t=(L[0]-L[1])/2
    colour=[Y/3-X/3-a for a in D]
    allc=[X]+list(D)+list(L)+[E]+[a-Y for a in D]+[l+Y/6+X/3+sg*t for l in colour for sg in (-1,1)]
    return allc,(colour,t,Y,X)
a,b,c,d,e=s.symbols('a b c d e')
X=(a+b+c+d+e)/2
charges,physical=lines(X,(a-X,b-X,c-X),X-d-e,(d-X,e-X))
idx=s.expand(sum(z**2/2-s.Rational(1,8) for z in charges))
print('index from physical lines',idx)
require(idx==2*(a*a+b*b+c*c+d*d+e*e-1))
def dim(z):
    k=z-F(3,2)
    require(k.denominator==1)
    return 0 if k in (-2,-1) else ((k+1)*(k+2)//2)
for n in (-5,-3,-1,1,3,5):
    x=F(3*n,2)
    cc,phys=lines(x,[-x/3]*3,x,[-x]*2)
    h=[dim(z) for z in cc]
    print('pure n',n,h,3*sum(h))
    require(3*sum(h)==18*n*n-6)
# All zero-free solutions must occur among these 64 sign patterns.
axes={}
for x,d1,d2,d3,l1,l2 in product([F(-1,2),F(1,2)],repeat=6):
    if d1+d2+d3+x!=-l1-l2-2*x: continue
    cc,(C,t,Y,X)=lines(x,[d1,d2,d3],-l1-l2-x,[l1,l2])
    if not all(abs(j)==F(1,2) for j in cc): continue
    axis=tuple(v+x for v in (d1,d2,d3,l1,l2))
    raw=(12*C[0],12*t,2*Y,4*X)
    require(all(i.denominator==1 for i in raw))
    key=add(tuple(map(int,raw)),f)
    require(key in K)
    axes[axis]=key
    print('kernel-free',tuple(map(int,axis)),'endpoint/f',key)
require(len(axes)==10)
for h in sorted(groups,key=lambda g:(len(g),sorted(g))):
    col=sum(k in h and not any(ax[-2:]) for ax,k in axes.items())
    weak=sum(k in h and any(ax[-2:]) for ax,k in axes.items())
    require(col==6*((8,0,0,4) in h) and weak==4*((0,6,2,4) in h))
    print('axes color/weak',col,weak,sorted(h))
# Construct matrices of curvature on vectors, spinors and S^2, without postulating trace ratios.
from sympy.physics.matrices import mgamma
gamma=[mgamma(0)]+[s.I*mgamma(i) for i in (1,2,3)]
pairs=list(combinations(range(4),2))
basis=[(i,i) for i in range(4)]+pairs
def symop(fun):
    M=s.zeros(10)
    for k,(i,j) in enumerate(basis):
        H=s.zeros(4)
        H[i,j]=H[j,i]=1
        Y=fun(H)
        for l,(a,b) in enumerate(basis): M[l,k]=Y[a,b]
    return M
def trace(product):
    R=[]
    om_v=om_s=om_t=T=0
    for i,j in pairs:
        if product and (i,j) not in [(0,1),(2,3)]: continue
        K=1 if product else s.Rational(1,3)
        J=s.zeros(4)
        J[i,j],J[j,i]=1,-1
        R.append((K,J))
        T+=4*K*K
        # Both index orderings contribute.
        for typ,O in enumerate((K*J,K*gamma[i]*gamma[j]/2,K*symop(lambda H:J*H-H*J))):
            val=2*(O*O).trace()
            if typ==0: om_v+=val
            elif typ==1: om_s+=val
            else: om_t+=val
    E=symop(lambda H:sum((2*K*J*H*J.T for K,J in R),s.zeros(4)))
    print('tensor T,E,E2,Omega2 and vector,spin Omega2',T,E.trace(),(E*E).trace(),om_t,om_v,om_s)
    coeff=s.Rational(1 if product else 3,1 if product else 2)/360
    def a(e,o):
        return coeff*((5*16-2*4+2*T)*e.rows+60*4*e.trace()+180*(e*e).trace()+30*o)
    return s.Matrix([a(E,om_t)-2*a(s.eye(4),om_v),a(s.Matrix([[-s.Rational(2,3)]]),0),
                     -a(-s.eye(4),om_s)/2,a(-s.eye(4),om_v)-2*a(s.zeros(1),0)])
sphere,prod=trace(False),trace(True)
print('signed A_g,s,w,1 on sphere/product',sphere.T,prod.T)
chi,v,D=s.symbols('chi v D')
A=s.Matrix.hstack(sphere,prod)*s.Matrix([[2,4],[1,s.Rational(2,3)]]).inv()*s.Matrix([chi,v])
print('all Einstein backgrounds',A.T)
for counts in [(1,4,45,12),(1,4,48,13)]:
    exponent=(D-A.dot(s.Matrix(counts)))/2
    print(counts,exponent)
    for geom in [(10,2,1),(6,4,s.Rational(2,3)),(8,3,s.Rational(3,4)),(4,4,v),(4,2,s.Rational(1,3))]:
        print(geom,exponent.subs(dict(zip((D,chi,v),geom))))
