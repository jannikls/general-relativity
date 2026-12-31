"""Fuchsian flux recursion, arbitrary b,s. Exact symbolic coefficient extraction."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sympy as sp
b,s=sp.symbols('b s')
def compute(l):
    L=l*(l+1)
    def col(w,u):
        y=[sp.Matrix([w,(-l-1)*w,u,-l*u])]
        for n in range(1,2*l+2):
            e=n-l-1
            A=B=C=D=0
            for j in range(1,n+1):
                W,P,U,Q=y[n-j]
                A+=sum((i+1)*s**i*b**(j-i) for i in range(j+1))*P
                C+=b**j*Q
                D+=L*s**j*U
                if j==1:
                    B+=-L*s*W+U
                    D+=3*L*s*b*W
            F,G=map(sp.factor,((e+1)*A+B,e*C+D))
            if n==2*l+1:
                return sp.Matrix([-F/(2*l+1),-G/(2*l+1)])
            t=n*(n-2*l-1)
            w,u=F/t,G/t
            y.append(sp.Matrix([w,e*w-A,u,(e+1)*u-C]).applyfunc(sp.factor))
    M=sp.Matrix.hstack(col(1,0),col(0,1)).applyfunc(sp.factor)
    print("ell",l,"beta")
    for row in M.tolist(): print(*row,sep=" | ")
    print("det",sp.factor(M.det()))
    assert sp.expand(M[1,0]-3*L*s*b*M[0,1])==0
    for v in [-M[0,0],-M[1,1],M.det()]:
        assert all(t>0 for t in sp.Poly(v,b,s).coeffs())
    if l==2:
        assert M[0,0]==-3*b**3*s**2/20
        assert sp.factor(M.det())==3*b**6*s**4/50
    print("weighted reciprocity, negative definiteness OK")
for l in (2,3,4,5): compute(l)

