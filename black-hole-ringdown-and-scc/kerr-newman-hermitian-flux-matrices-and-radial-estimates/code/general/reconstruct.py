"""Reconstruct B by a sparse rational nullspace problem, without reading either package."""
from sympy import symbols, expand, Poly, SparseMatrix, cancel, Matrix, Rational as R, eye
from itertools import product
def need(test, tag):
    if not test: raise ArithmeticError(tag)
    print("verified",tag,flush=True)
x,d,v,t,u,p,l=symbols('x d v t u p L')
gens=(x,d,v,t,u,p,l)
def deriv(f):
    return sum(a*f.diff(z) for z,a in zip(gens,[1,2*x,2*p*u-t*x,0,2*p*t]))
# State (w, Delta*w#). A radial length has weight one. Coefficient space
# allows cubic dependence on all five remaining letters. Simultaneous
# reversal of frequency and m makes both diagonal entries odd.
basis=[]
for j,wt in enumerate((3,2,2,1)):
    for i,k,b,h,g in product(range(4),repeat=5):
        if i+k+b+h+g>3 or (i+k+b)%2 != int(j!=1): continue
        a=wt-i+k
        for n in range(1+a//2):
            basis.append((j,x**(a-2*n)*d**n*v**i*t**k*u**b*p**h*l**g))
rows={}
nz={}
for col,(j,f) in enumerate(basis):
    X,Y,Z,T=[f if j==r else 0 for r in range(4)]
    terms=[2*d*(u*Y+(3*p+l)*Z),
           u*(X+d*T)-2*x*Y+2*(v+t*d)*Z,
           (l-3*p)*X+(l+3*p)*d*T-2*x*Z-2*(v+t*d)*Y,
           2*(u*Y+(l-3*p)*Z)-4*x*T]
    terms[j]+=d*deriv(f)
    for r,term in enumerate(terms):
        for mono,c in Poly(term,*gens).terms():
            if c: nz[rows.setdefault((r,mono),len(rows)),col]=c
A=SparseMatrix(len(rows),len(basis),nz)
kernel=A.nullspace()
print('shape, nonzeros, nullity',A.shape,len(nz),len(kernel))
need(len(kernel)==1 and (A*kernel[0]).is_zero_matrix,'rational kernel')
coeff=-8*kernel[0]/kernel[0][basis.index((0,v**3))]
X,Y,Z,T=[sum(f*c for (j,f),c in zip(basis,coeff) if j==r) for r in range(4)]
for name,a in zip(('X','Y/d','Z/d','T/d^2'),[X,Y,Z,T]): print(name,'=',a)
need(expand(X.subs(d,0)+8*v*(v*v+x*x))==0,'horizon normalization')
ratio=cancel((Y*Y+Z*Z-X*T)/d**2)
need(ratio.is_polynomial(*gens) and expand(deriv(ratio))==0,'Delta^4 divides original minus determinant, quotient constant')
# The physical substitution is valid at x=0 as a polynomial identity, even
# though this is outside the exterior. W=omega/D, z=D*j, a=j/W.
Q,W,j,m,e=symbols('Q W j m e')
q=Q**2
D=1-q
C=3/(2*Q)
omega=D*W
def normal(f):
    return cancel(f.subs({x:0,d:j*j/W**2-D,v:D*(W+j*j/W)-m*j/W,t:2*q*W,u:2*Q*D*W,p:1/(2*Q)}))
J=normal(ratio)
N=expand(J-16*q*omega**2)
need(not N.has(W),'separation of radial frequency')
# Build solution jets for the gauge-multiplied angular column at the equator.
# The matrix below is the Taylor polynomial of h times its ODE generator.
z=D*j
B=2*Q*j
F=[eye(2)]
g=[Matrix([[2*j-2*m,C-l],[C+l,-2*q*j]]),
   Matrix([[0,B],[B,4]]),
   Matrix([[-2*j,l-C],[0,2*q*j]]),Matrix([[0,-B],[0,0]])]
for n in range(4):
    a=sum((g[k]*F[n-k] for k in range(n+1)),Matrix.zeros(2))
    if n>=2: a+=(n-1)*F[n-1]
    F.append((a/(n+1)).applyfunc(expand))
b=6*(F[3]-F[1])[0,:]
a=(24*(F[4]-F[2])[0,:]-2*(j-m)*b)/(C+l)
S=a.col_join(-b).applyfunc(cancel)
need(all(cancel(h)==0 for h in S*S-N*eye(2)),'angular reflected square from two Cauchy jets equals radial quotient minus 16 q omega^2')
# Kubota, Kyutoku and Motohashi (2612.23784) Eq. (4), M=1.
H=3*(l-C)/Q
E=l*l-C*C
xx=j*(j-m)
yy=j*j
kkm=H**2*(E+2)**2+144*omega**2-R(4,3)*H*(36+30*H+12*q*H+12*q*H**2+q**2*H**3)*xx+16*H*D*(6+q*H)*yy+48*(3+6*q*H+q*q*H*H)*xx**2-576*q*D*xx*yy-576*q*q*xx**3
need(cancel(kkm-9*J/q)==0,'KKM Eq. (4) = 72 c / Q^2 at all m')
need(cancel(kkm.subs(m,0)-9*J.subs(m,0)/q)==0,'KKM axisymmetric specialization')
need(cancel(J-J.subs(m,-m))!=0,'m-only reversal is detectable')
need(J.subs({Q:R(1,2),W:R(8,3),j:R(4,3),l:2,m:1})/8==-R(811,5832),'negative off-spectrum c')
alpha=j*(j-m)
for sign,scaled,goal in [(1,9*J/q,e**2*(e+2)**2-8*e*(alpha*(5*e+6)-12*j*j)+144*(alpha**2+W**2)),(-1,q*N/9,(e+2)**2-4*alpha)]:
    f=cancel(scaled.subs(l,sign*(C+Q*e/3)))
    need(f.as_numer_denom()[1].subs(Q,0)!=0 and expand(f.subs(Q,0)-goal)==0,'continuous scaled Kerr chart '+str(sign))
need(R(1,100)-(1-R(9,10)**2)/27==R(2,675)>R(1,500) and R(1,100)<R(1,27),'RN sign-test limits')
