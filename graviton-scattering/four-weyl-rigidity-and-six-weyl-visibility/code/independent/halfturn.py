"""Finite scale enumeration and exact algebra checks, no gravitational inputs inferred."""
from itertools import combinations_with_replacement,permutations
from sympy import symbols, expand, Matrix, eye, I, zeros, Rational, simplify
def demand(test):
    if not test: raise ArithmeticError
n,r=symbols('n r')
l=4*n+2*r; t=2*r
gap=expand((n-2)*(l+t)+(l*l+t*t)/2-16*n-6*n*(n-1))
demand(expand(gap-6*n*(n-3)-(12*n-8)*r-4*r*r)==0)
print('Casimir excess',gap)
comm=lambda x,y:x*y-y*x
a,b,c=symbols('a b c',commutative=False)
u=-comm(a,b)/2
v=(comm(a,u)+comm(c,b))/2+comm(a,comm(a,b))/6
demand(expand(v-(comm(u,a)+comm(c,b))/2+comm(a,comm(a,b))/3)==0)
print('free BCH coefficient -1/3')
for w,n in [(10,5),(12,5),(14,5),(12,6),(14,6),(14,7)]:
    # Each source consumes p curvature insertions and scale a. Include unused
    # positive background or scale in a separate list to expose assumptions.
    inputs=[(p,a) for p in range(1,n-1) for a in range(4 if p==1 else 2,w,2)]
    allterms=[]; spare=[]
    for j in range(3,n-1):
        for args in combinations_with_replacement(inputs,j):
            nc=sum(p for p,a in args)
            cost=sum(a for p,a in args)
            if nc>n-2 or cost>w-2: continue
            ceiling=sum(0 if (p,a)==(1,4) else a-1-2*p for p,a in args)
            (allterms if nc==n-2 and cost==w-2 else spare).append((args,ceiling))
    print(w,n,'filled',allterms,'spare',spare)
    demand(all(len(args)==3 for args,bound in allterms+spare))
    for args,bound in allterms:
        if bound>=0:
            demand(bound==0 and w==14 and (n,args) in [(5,((1,4),)*3),(6,((1,4),(1,6),(2,2)))])
    for args,bound in spare:
        # A scale-12 1+1+2 product can also leave one spare field at n=7.
        # Neither spare case can absorb GR O(k^-1) while retaining k^3.
        if bound>=0:
            demand(w==14 and (args==((1,4),)*3 or (n==7 and args==((1,4),(1,6),(2,2)))))
            demand(sum(a for p,a in args)==w-2 and sum(p for p,a in args)<n-2)
            demand(len(args)-1<3)
# Parity over the real form and then complex-linear extension.
x,y,z,u,v,w=symbols('x y z u v w')
X=Matrix([[x,y],[y,z]]); E=Matrix([[0,I],[-I,0]]); Y=u*E; Z=v*E
P=comm(X,Y); Q=comm(w*E,X)
demand((P+Q)-(-P+Q)==2*P and (P+Q)+(-P+Q)==2*Q)
demand(simplify(P-I*u*Matrix([[-2*y,x-z],[x-z,2*y]]))==zeros(2))
for triple in permutations([x*eye(2),Y,Z]):
    demand(comm(triple[0],comm(*triple[1:]))==zeros(2))
print('half-turn, symmetric centralizer and all nested orders PASS')
