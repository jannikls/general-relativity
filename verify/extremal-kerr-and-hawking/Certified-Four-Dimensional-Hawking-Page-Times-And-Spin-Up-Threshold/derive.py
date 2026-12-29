"""Reconstruct the first-order spin maps from polynomial linear systems."""
import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
import sympy as S
r,z,v,L,w,u=S.symbols('r z v L w u', real=True)
D=r*(r-2)
F=D/r**2
def zero(x):
    if S.cancel(x)!=0:raise ValueError(x)
def poly(a,i,j):
    return sum(S.Symbol(a+str(k))*r**k for k in range(i,j+1))
def solve_map(h):
    # z=iw, v=iu. Factor exp(-i Phi) out of X.
    k=z*r**2-v
    lam=L-h*(h-1)+2*z*v*(1+h*h/L)
    p=((1+h)*D.diff(r)-2*k)/D
    q=(-(4*h+2)*z*r-lam+2*h)/D
    chi=k/r**2
    P=(F.diff(r)-2*chi)/F
    axial=(S.Symbol('C')*r+S.Symbol('E'))*F/(L*r**6) if h==2 else 0
    Q=(chi**2-z**2-F*chi.diff(r)-F*(L/r**2+2*(1-h*h)/r**3)+4*z*v/r**3-v*axial/z)/F**2
    power=2*h+1
    A=r**power
    B=S.Integer(0)
    if h:
        A+=poly('a',2,2*h)+v*poly('u',1-h,2*h)
        B=(r-2)*(poly('b',2,2*h)+v*poly('t',1-h,2*h-1))
    # Row (a,b) represents a*y+b*y_r. Differentiate using the Teukolsky equation.
    def step(a,b):return a.diff(r)-q*b,a+b.diff(r)-p*b
    c,d=step(A,B)
    e,f=step(c,d)
    sol={}
    terms=[e+P*c+Q*A,f+P*d+Q*B]
    for order in (0,1):
        eq=[]
        for part in terms:
            comp=part.diff(v,order).subs(v,0).subs(sol)
            eq.extend(S.Poly(S.together(comp).as_numer_denom()[0],r).all_coeffs())
        unknowns=sorted(set().union(*(x.free_symbols for x in eq))-{r,z,L,v},key=str)
        if unknowns:
            vals,=S.linsolve(eq,unknowns)
            sol.update(dict(zip(unknowns,vals)))
            if set().union(*(value.free_symbols for value in vals))-{L,z}:raise ValueError('map ambiguous')
        for expression in eq:zero(expression.subs(sol))
    print(h,{str(i):str(S.factor(j)) for i,j in sol.items()})
    A=A.subs(sol);B=B.subs(sol)
    if h==2:zero(axial.subs(sol)-24*F*(3*r-7)/(L*r**6))
    zero(B.subs(r,2));zero(S.limit(A/r**power,r,S.oo)-1);zero(S.limit(B/r**(power+1),r,S.oo))
    H=A.subs({r:2,z:S.I*w,v:S.I*u})
    k=4*w-u
    check=k*H*S.conjugate(H)/(4*w)-[k/w,k*(1+k**2)/w**3,k*(4+k**2)*(1+k**2)/w**5][h]
    zero(check.subs(u,0));zero(check.diff(u).subs(u,0))
    print('PASS map and current',h)
for h in (0,1,2):solve_map(h)
a,m=S.symbols('a m',real=True)
U=r*r+a*a
delta=U-2*r
G=r*delta/U**2
zero(G*G+delta/U*G.diff(r)-delta*(2*r**3+a*a*r*(r-4)+a**4)/U**4)
# Dirac elimination for G_x = i xi G + W F_1
xi=w-u/r**2
K=r**2*xi
logW=(3-r)/r**2
zero((F.diff(r)-logW)/F-D.diff(r)/(2*D))
zero((-F*xi.diff(r)+xi*logW)/F**2-((r-1)*K/D**2-2*w*r/D))
print('PASS scalar measure and Dirac reduction')
