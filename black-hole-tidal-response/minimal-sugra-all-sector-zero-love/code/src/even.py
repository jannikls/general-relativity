"""Find equal-rod solutions as A(x,y)+S B(x,y), with polynomial A,B."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
import sympy as s
x,y,S=s.symbols('x y S')
Y=1-y*y
def dx(f):return f.diff(x)+x/S*f.diff(S)
def dy(f):return f.diff(y)+y/S*f.diff(S)
def residual(p,m):
    r=s.cancel(2*S**3*Y*(dx((x*x-1)*dx(p))+dy(Y*dy(p)))-m*m*S**2*(S+x)*p)
    return s.Poly(s.rem(s.expand(r),S*S-x*x-y*y+1,S),x,y,S,domain=s.QQ)
def solve(l,m):
    for d in [0,2,4]:
        terms=[x**a*y**c*S**b for b in (0,1) for a in range((l-b)%2,l+d+1-b,2) for c in range(l%2,l+d+1,2)]
        cols=[residual(t,m).as_dict() for t in terms]
        mat=s.Matrix([[v.get(i,0) for v in cols] for i in sorted(set().union(*cols))])
        basis=mat.nullspace()
        if basis:break
    print(l,m,'dim',len(basis))
    for u in basis:
        f=s.factor(sum(a*b for a,b in zip(u,terms)))
        print('  ',f,'leading',s.factor(s.expand(f.subs(S,x)).coeff(x,l)))
        assert residual(f,m).is_zero
        if l<=4 and s.expand(f.subs(S,x)).coeff(x,l):
            import json
            with open('even.jsonl','a') as fp:
                print(json.dumps([l,m,[[*a,int(b)] for a,b in s.Poly(s.fraction(f)[0],x,y,S).terms()]]),file=fp)
open('even.jsonl','w').close()
for i in [(2,0),(3,0),(2,2),(3,2),(4,2),(4,4),(5,2),(5,4),(6,6)]:solve(*i)
