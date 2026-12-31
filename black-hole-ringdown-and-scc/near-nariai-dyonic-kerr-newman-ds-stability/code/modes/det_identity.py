"""Re-expand the C++ formula, compare to the coupled intertwiner at r=0."""
from fractions import Fraction as F
import ast
from pathlib import Path
import re


def check(ok, *args):
    if not ok:
        raise ArithmeticError(args)


class Laurent(dict):
    """Integer powers in E,u,v,W,Z,n with rational coefficients."""
    def __init__(self, value):
        terms = value if isinstance(value, dict) else {(0,)*6: value}
        super().__init__((k, c) for k, c in terms.items() if c)

    def __neg__(self):
        return Laurent({k:-c for k,c in self.items()})

    def __add__(self, rhs):
        data = self.copy()
        for k,c in Laurent(rhs).items():
            data[k] = data.get(k, 0) + c
        return Laurent(data)

    __radd__ = __add__

    def __sub__(self, rhs):
        return self + (-rhs)

    def __rsub__(self, lhs):
        return lhs + (-self)

    def __mul__(self, rhs):
        data = {}
        right = Laurent(rhs)
        for k,c in self.items():
            for j,b in right.items():
                m = tuple(a+d for a,d in zip(k,j))
                data[m] = data.get(m, 0) + c*b
        return Laurent(data)

    __rmul__ = __mul__


def parse(node, env):
    if isinstance(node, ast.Name):
        return env[node.id]
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return node.value
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -parse(node.operand, env)
    if isinstance(node, ast.BinOp):
        a,b = parse(node.left, env), parse(node.right, env)
        if isinstance(node.op, ast.Add):
            return a+b
        if isinstance(node.op, ast.Sub):
            return a-b
        if isinstance(node.op, ast.Mult):
            return a*b
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == 'sq' and len(node.args)==1 and not node.keywords):
        x = parse(node.args[0], env)
        return x*x
    raise ValueError(ast.dump(node))


def match_H(src):
    # Check that the coefficient actually used by the interval code
    # encloses H=f/E and that the geometry test is for h*q.
    import sympy as S
    geom,calc=src.split('void verify(')
    q,E,u,h,v2,he=S.symbols('q E u h v2 he')
    # a^2=e*u and v^2=(1+u)*(1-h*e) from the separating quadratic.
    b=1+u
    f=b-v2
    exact=S.cancel((f/E).subs({v2:b*(1-he)}).subs({he:h*q*E}))
    check(exact==S.expand(b*h*q),'charge scaling')
    def interpret(node,hq):
        if isinstance(node,ast.Constant) and type(node.value) is int:
            return S.Integer(node.value)
        if isinstance(node,ast.Name) and node.id=='b':
            return b
        if isinstance(node,ast.BinOp):
            left=interpret(node.left,hq)
            right=interpret(node.right,hq)
            if isinstance(node.op,ast.Mult): return left*right
            if isinstance(node.op,ast.Div) and right.is_number and right!=0: return left/right
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and not node.keywords:
            vals=[interpret(a,hq) for a in node.args]
            if node.func.id=='Arb' and len(vals)==1: return vals[0]
            if node.func.id=='hull' and vals==[24,29]:
                return 1000*hq
        raise ArithmeticError('unsupported H expression')
    expr,=re.findall(r'const Arb H=([^;]+);', calc)
    actual=interpret(ast.parse(expr,mode='eval').body,h*q)
    check(S.cancel(actual-exact)==0,'missing b in determinant enclosure')
    check('hg=h*q;' in geom and '(1000*hg>24)&&(1000*hg<29)' in geom,'geometry range')
    check(S.cancel(exact-h*q)!=0,'old coefficient mutation')
    print('PASS H=f/E=b*hq in interval source and charge normalization')


def verify():
    here = Path(__file__).resolve().parent
    table = (here/'intertwiner.tsv').read_bytes()
    # Evaluate N(0)/lambda^3 with w=i W lambda, z=i Z lambda.
    entries = [[Laurent(0), Laurent(0)] for i in range(4)]
    for row in table.decode().splitlines()[1:]:
        *exps, coeff = row.split()
        j,r,i,a,b,w,z,m = map(int,exps)
        if r:
            continue
        idx = i,a,b,w,z,3-w-z-m
        check(min(idx)>=0, 'non-polynomial rescaling')
        entries[j][(w+z)%2] += Laurent({idx:F(coeff)*(-1)**((w+z)//2)})
    (a,b), (c,d), (e,f), (g,h) = entries
    check(a==g and b==-h and not c and not e, 'adjoint symmetry')
    determinant = a*a + b*b + d*f

    def var(i, power=1):
        return Laurent({tuple(power*int(i==j) for j in range(6)):1})

    E,u,v,W,Z,n = map(var,range(6))
    b,w = 1+u,v*v
    f,p,y = b-w,var(2,-2),v*n
    # H=f/E in the determinant. The geometry coefficient hg in W is H/b.
    H = f*var(0,-1)
    env = dict(w=w,p=p,y=y,b=b,u=u,H=H,f=f,t=y*y,l=3*y-2,T=4-4*y-3*y*y)
    src = (here/'det.cpp').read_text()
    match_H(src)
    for name in ('C0','C1','C2','C','A0','A1','A2','A','Az','J'):
        rhs, = re.findall(r'(?<!\w)'+name+r'=([^,;]+)',src.split('void verify(')[1])
        env[name] = parse(ast.parse(rhs, mode='eval').body, env)
    C,A,Az,J,T = (env[k] for k in ('C','A','Az','J','T'))
    X = 16*b*W*Z
    val = (C*C-X*(A-Az*Z*Z)+X*X*(12-12*y-5*y*y-16*W*Z)
           +256*b*b*W*W*n*n*(E*(T-16*W*Z)+4*n*n)+J*Z*Z)
    D0 = E*b*(1+E*u)
    check(16384*determinant==D0*D0*E*E*val, 'determinant polynomial')
    check(16384*determinant!=D0*D0*val, 'must retain E^2')
    print("PASS exact spin determinant, C++ expansion against local polynomial at r=0,",
          len(determinant), "nonzero coefficients.")


if __name__ == '__main__':
    verify()
