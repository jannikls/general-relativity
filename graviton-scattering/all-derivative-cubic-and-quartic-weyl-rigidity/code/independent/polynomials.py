if not __debug__: raise SystemExit(90)
import sympy as s
w,I,c,N,M,L,R,Q,B=s.symbols('w I c N M L R Q B')
A,D=s.symbols('A D')
# Recover recurrence by solving for unknown coefficients, rather than imposing covariance.
v= -6*I**2*(L+N)+A*I*((2-2*w)*M-w*I*L+w*(w-2)*I*N)+D*(-2*w*I*M+w*w*I**2*N)
sol=s.solve(s.Poly(v,L,M,N).coeffs(),[A,D],dict=True)
if len(sol)!=1 or s.cancel(sol[0][A]+6/w) or s.cancel(sol[0][D]-6*(w-1)/w**2):raise ArithmeticError(sol)
print("Unique recurrence",sol)
W=1+c*I
trace=1-w*c*I/W
if s.cancel(s.diff(I/W**w,I)*W**w-trace):raise ArithmeticError()
if trace.subs({w:4,c:1,I:s.Rational(1,5)})!=s.Rational(1,3):raise ArithmeticError()
print("Weight four at cI = 1/5 gives trace multiplier 1/3")
if trace.subs({w:4,c:1,I:1})!=-1 or trace.subs({w:4,c:1,I:s.Rational(1,3)})!=0:raise ArithmeticError()
print("Regular full trace example -1. Singular 1/3. Weights",[6*2**i-2 for i in range(7)])
t,u=s.symbols('t u'); v=-t-u
for r in range(2,25):
 P=sum(a**r*(a**2-6*b*d) for a,b,d in [(t,u,v),(u,v,t),(v,t,u)])
 if s.expand(P).coeff(t,r%2)!=(10-r if r%2 else 2)*u**(r+2-r%2): raise ArithmeticError(r)
print('Soft coefficients 2..24 ok')
# Orthogonal complementary rows specified directly by minors [ij] = eps_ijkl <kl>.
# At a regular pp point with angle legs 3 and 4 parallel the first channel vanishes.
def row(r,sector,n,pp):
    x,y=2*n+3,n**2+3
    if pp and sector=='same': x=0
    z=-x-y
    if sector=='mixed': return [y**(r-2*j)*(x*z)**j for j in range(r//2+1)]
    d=r+(4 if sector=='same' else -2)
    return [(x*x+y*y+z*z)**i*(x*y*z)**j for i in range(d+1) for j in range(d+1) if 2*i+3*j==d]
for sector in ('mixed','same','single'):
 for r in range(0,13):
    val=[]
    for pp in [False,True]:
        T=[row(r,sector,n,pp) for n in range(1,16)]
        val.append(s.Matrix(T).rank() if T[0] else 0)
    if val[0]!=len(T[0]) or val[1]!=(int(r%2==0) if sector=='same' else val[0]): raise ArithmeticError((sector,r,val))
    print(sector,r,'reduced polynomial ranks',*val)
if s.Matrix([[y,1] for y in [1,2]]).det()!=-1:raise ArithmeticError()
print("POLYNOMIALS COMPLETE")
