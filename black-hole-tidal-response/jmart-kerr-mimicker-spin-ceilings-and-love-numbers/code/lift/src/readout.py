"""Independent asymptotic and background checks, including angular support."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from seed import *
from love import G,Q,D,systems,modes
def cancel(A):return A.applyfunc(s.cancel)
# e^-4U = u (G^-1)_tt, e^4Phi = u det G. Clear denominators before expanding.
Y=cancel(G.T*M*G)
p=Y[6,6]
A=cancel(Y[:3,:3]-Y[:3,6]*Y[6,:3]/p)
F=x*x+3-4*c*c
aa=F+10*(x-1+4*(1-c));bb=F+18*(x-1+4*(1+c))
gg=(aa*F-216*(x-1+6*(1+c))**2)/bb
dd=(65*bb-76*F+20*gg*F/aa)/9
h1=aa+(aa-gg)*2/3;h5=aa+(aa-gg)*10/3
assert s.cancel(p*A[0,0]-aa*dd/F**2)==0
assert s.cancel(p*h1*h1-A.det()*h5*h5)==0
print("GRS warp and dilaton rational identities PASS, c_GRS=-c",flush=True)
b=modes(2)
z=systems['2']
src=[s.zeros(8),s.zeros(8)];tail=[s.zeros(8),s.zeros(8)]
for j in range(16):
    T,R=pair(2,j,2)
    for V,n,out in [(T,2,src),(R,-3,tail)]:
        for v in V.todok().values():
            P=coeff(v)
            assert all(not a for i,a in P.items() if i>n)
            assert not P.get(n,s.S.Zero).has(c)
        L0=V.applyfunc(lambda v:coeff(v).get(n,s.S.Zero))
        for tide in range(2):
            out[tide]+=L0*s.sqrt(s.Rational(z['scales'][j])*(1 if tide==0 else 39))*s.Rational(z['solution'][j][tide])
def potential(L0):
    # delta ln(e^4U)/4 and delta psi3/2 at the asymptotic vacuum.
    A=G.T*L0*G
    return [s.simplify((A[6,6]+A[0,0])/4),s.simplify(A[3,6]/2)]
U0=s.Matrix(list(map(potential,src)))
K=s.Matrix(list(map(potential,tail)))
assert U0==s.eye(2) and K==s.Matrix([[-87616,-16000*s.sqrt(39)],[-16000*s.sqrt(39),-87616]])
print("All higher powers zero. Angular dependence exactly 1-c^2. Sources",U0,"responses",K,"PASS")

