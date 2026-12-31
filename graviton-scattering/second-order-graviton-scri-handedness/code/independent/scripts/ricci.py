"""Generate our odd c=3 source from Ricci using the difference of two connections.
The angular derivative of the mixed connection is transferred onto the test function.
The two inputs have azimuthal numbers +2,-2. No package generator used.
"""
from pathlib import Path
import sympy as s
import functools,sys
x,r,f,a,b=s.symbols('x r f a b')
p=1-x*x
L=range(4)
g=s.diag(-f,f,r*r/p,r*r*p)
gi=g.inv()
dr={r:f,f:2*f/r**2}
def D(v):
    return sum(v.diff(u)*dr[u] for u in v.free_symbols if u in dr)
def deriv(k,y,nu,m):
    return (lambda:nu*y,lambda:D(y),lambda:y.diff(x),lambda:s.I*m*y)[k]()
def lower(h,nu,m):
    @functools.cache
    def part(i,j,k):return deriv(i,h[j,k],nu,m)
    @functools.cache
    def K(i,j,k):return (part(j,i,k)+part(k,i,j)-part(i,j,k))/2
    return K
G=lower(g,0,0)
@functools.cache
def bg(k,i,j):return s.cancel(gi[k,k]*G(k,i,j))
def tensor(tag,nu,m,odd):
    # Coefficients multiply scalar, gradient (or rotated gradient), and STF strain.
    h=s.zeros(4)
    t,u,v,w,l,j,k=s.symbols(' '.join(tag+z for z in 'tuvwljk'))
    for z in (t,u,v,w,l,j,k):
        for i in range(3):
            dr[z]=s.Symbol(str(z)+'d')
            z=dr[z]
    if not odd:
        h[0,0]=3*p*t; h[1,1]=3*p*v; h[1,0]=h[0,1]=3*p*u
    # In this orientation X^phi=-P', X^x=i m P
    grad=(3*s.I*m,6*x*p) if odd else (-6*x,3*s.I*m*p)
    for i,comp in enumerate(grad,2):
        if not odd:h[i,0]=h[0,i]=j*comp
        h[i,1]=h[1,i]=k*comp
    plus,cross=3*(1+x*x),-3*s.I*m*x
    if odd:plus,cross=cross,-plus
    h[2,2]=l*plus/p+(0 if odd else 3*w)
    h[3,3]=-l*p*plus+(0 if odd else 3*w*p*p)
    h[2,3]=h[3,2]=l*cross
    H=lower(h,nu,m)
    @functools.cache
    def C(k,i,j):
        return s.expand(gi[k,k]*(H(k,i,j)-sum(h[k,z]*bg(z,i,j) for z in L)))
    return h,C
def moment(y):
    # Separate angular coefficients without expanding denominators as x-polynomials.
    terms={}
    for v in s.Add.make_args(s.expand(y,frac=False,denom=False)):
        q,t=v.as_independent(x,as_Add=False)
        c,z=q.as_coeff_Mul()
        terms[z]=terms.get(z,0)+c*t
    out=0
    for z,y in terms.items():
        poly=s.Poly(s.cancel(y),x)
        out+=z*sum(2*t/(k+1) for (k,),t in poly.terms() if k%2==0)
    return s.expand(out)
def build(odd):
    h,U=tensor('h',a,2,odd)
    j,V=tensor('j',b,-2,odd)
    @functools.cache
    def mix(k,i,beta):
        return -gi[k,k]*sum(h[k,z]*V(z,i,beta)+j[k,z]*U(z,i,beta) for z in L)
    # Product C^k_kl C^l_ij - C^k_jl C^l_ki and covariant divergence
    phi=3
    Y=-(15*x*x-3)*s.Rational(7,48)
    def proj(i):
        div=(a+b)*mix(0,i,phi)+(2/r**2+2*f/r)*mix(1,i,phi)
        div+=sum(bg(z,i,phi)*mix(k,k,z)-bg(z,k,i)*mix(k,z,phi)-bg(z,k,phi)*mix(k,i,z)
                for k in L for z in L)
        div+=sum(J(k,k,z)*K(z,i,phi)-J(k,phi,z)*K(z,k,i)
                for k in L for z in L for J,K in [(U,V),(V,U)])
        return moment(Y*div-Y.diff(x)*mix(2,i,phi))+D(moment(Y*mix(1,i,phi)))
    rt,rs=proj(0),proj(1)
    src=s.expand(2*r*(D(rt)-(a+b)*rs)/5)
    print('BB' if odd else 'EE','terms',len(s.Add.make_args(src)),flush=True)
    # Substitute radial equations only after the angular projection.
    z,y,o,v=s.symbols('z y o v')
    W=f*(6-6/r)/r**2 if odd else f*2*(12*r**3+12*r*r+18*r+9)/(r**3*(2*r+3)**2)
    sub={}
    for name,k,t,u in [('h',a,z,y),('j',b,o,v)]:
        dr[t]=u; dr[u]=(k*k+W)*t
        d=3/(2*r+3)
        vec=[0,0,0,0,-(f*t+r*u)/k,0,-2*f*t/(k*r)] if odd else [
            r*W*t/2-f*d*u,-f*(k*d+W/(2*k))*t,-r*W*t/2-f*d*u,-r*d*f*t,r*t,-f*u/(2*k),-f*t/2]
        for tag,val in zip('tuvwljk',vec):
            key=s.Symbol(name+tag)
            for i in range(4):
                if key in src.free_symbols: sub[key]=val
                if i<3 and val!=0 and dr[key] in src.free_symbols:
                    val=D(val);key=dr[key]
                else:break
    e=src.xreplace(sub)
    assert e.free_symbols<={a,b,f,r,z,y,o,v},e.free_symbols
    from sympy.printing.pycode import PythonCodePrinter
    class ArbPrinter(PythonCodePrinter):
        def _print_ImaginaryUnit(self,e):return 'I'
        def _print_Rational(self,e):return '(A(%d)/%d)'%(e.p,e.q)
    printer=ArbPrinter()
    code=['def '+('bb' if odd else 'ee')+'(r,f,a,b,z,y,o,v):']
    pieces,last=s.cse(e,symbols=s.numbered_symbols('u'))
    for var,ex in pieces: code.append('    '+str(var)+'='+printer.doprint(ex))
    code.append('    return sum(['+', '.join(printer.doprint(t) for t in s.Add.make_args(last[0]))+'])')
    import ast
    class FixDivision(ast.NodeTransformer):
        def visit_BinOp(self,n):
            self.generic_visit(n)
            if isinstance(n.op,ast.Div):
                n.left=ast.BinOp(ast.Call(ast.Name('A',ast.Load()),[ast.Constant(1)],[]),ast.Mult(),n.left)
            return n
    return ast.unparse(FixDivision().visit(ast.parse('\n'.join(code))))+'\n'
if __name__=='__main__':
    body='from flint import arb as A, acb\nI=acb(0,1)\n'+build(False)+build(True)
    Path(__file__).with_name('derived.py').write_text(body)
