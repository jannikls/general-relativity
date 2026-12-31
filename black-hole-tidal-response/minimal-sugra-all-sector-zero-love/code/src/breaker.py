"""Matrix Frobenius recurrence in (w/r,v,z/r,q) with t=1/r."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
import sympy as S
b,s,u,t,n=S.symbols('b s lambda t n')
A=1-s*t; B=1-b*t
def pencil(l):
    L=l*(l+1)
    g=lambda a,c:L-n*(n+1)*A*B-a*t*(1-c*t)*(n+1)+3*b*s*t*t-2*c*t
    f=lambda a,c:L-(1-c*t)*n*((1-a*t)*(n-1)+2-a*t)
    return S.Matrix([[g(b,s),4*t,0,0],[3*L*b*s*t/4,f(b,s),0,3*u*b*s*t*A*n],
      [0,0,g(s,b),3*b*s*t],[0,4*u*t*B*n/3,L*t,f(s,b)]]).expand()
for l in (2,3):
    p=pencil(l)
    mats=[p.applyfunc(lambda q:q.coeff(t,k)) for k in range(3)]
    assert (mats[0]-(l*(l+1)-n*(n+1))*S.eye(4)).expand()==S.zeros(4)
    coeff=[S.eye(4)]
    for j in range(1,2*l+2):
        rhs=-sum((mats[k].subs(n,l-j+k)*coeff[j-k] for k in range(1,min(2,j)+1)),S.zeros(4))
        coeff.append((rhs/(j*(2*l+1-j) if j<=2*l else 2*l+1)).applyfunc(S.expand))
    beta=coeff[-1]
    assert beta.subs(u,1)==beta.subs(u,-1)==S.zeros(4)
    print('l',l,'beta_ww',S.factor(beta[0,0]),'all 16 zero at +-1')
    if l==2:
        assert S.expand(beta[0,0]+3*b**3*s**2*(1-u*u)/20)==0
        print(beta.applyfunc(S.factor))
    for val in (0,S.Rational(1,2)):
        M=beta.subs({u:val,s:1,b:2})
        print('lambda',val,'beta_ww(2,1)',M[0,0],'rank',M.rank())
