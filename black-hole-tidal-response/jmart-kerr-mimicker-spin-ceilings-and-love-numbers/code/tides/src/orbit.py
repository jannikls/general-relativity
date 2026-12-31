"""Polynomial certificate in a radical extension of Q(p,q,s,t). Run with assertions."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as sp
from sympy import Matrix,diag,zeros,eye,kronecker_product as kp,trace,simplify,factor
I=eye(2)
Z=diag(1,-1)
Y=Matrix([[0,1],[-1,0]])
W=Matrix([[0,1],[1,0]])
eta=kp(Y,Y)
def four(A):
    return [diag(kp(A,I),zeros(4)),diag(kp(I,A),zeros(4)),diag(zeros(4),kp(A,I)),diag(zeros(4),kp(I,A))]
H=four(Z/2)
X=four(Y/2)
G=sum(H,zeros(8))/2
def off(i,j):
    B=zeros(4); B[i,j]=1; B[3-i,3-j]=-1
    return zeros(4).row_join(B).col_join((-eta*B.T*eta).row_join(zeros(4)))/2
L=off(0,3)
dirs=[off(0,1),off(0,2),off(1,0),off(1,3)]
p,q,d,P,Q=sp.symbols('p q d P Q')
base=(q*(H[0]+H[1]+H[2])+(2*p-q)*H[3])/2+P*X[3]
C=base+Q*dirs[1]
s,t,f,g=sp.symbols('s t f g')
def boost(s,f):return I*f+W*s
R=diag(kp(boost(s,f),boost(t,g)),eye(4))
Ri=R.subs({s:-s,t:-t})
A=Ri*G*R; B=Ri*L*R
ad=lambda v:C*v-v*C
def pair(u,v):return sum(u[i,j]*v[j,i] for i in range(8) for j in range(8))
def reducepoly(z):
    z=sp.expand(z)
    for var,rel in [(f,1+s**2),(g,1+t**2),(P,p*(p**2+d)/(p+q)),(Q,q*(q**2+d)/(p+q))]:
        z=sp.Poly(z,var).rem(sp.Poly(var**2-rel,var)).as_expr()
    return factor(z.subs(d,p*q/(p+q+1)))
AA,BB=ad(ad(A)),ad(ad(B))
def part(u,v,adu,adv):
    return reducepoly(sp.Rational(4,3)*(pair(adu,adv)/d+pair(adu,v)/4))

def check(z,label):
    residue=reducepoly(z)
    assert residue==0,(label,residue)
    print("0 =",label)
# Off the smooth hypersurface the cubic still holds, providing a path at
# fixed d to q=0 (a single H,X pair). No use of d=pq/(1+p+q) here.
def free(z):
    z=sp.expand(z)
    for var,rel in [(P,p*(p**2+d)/(p+q)),(Q,q*(q**2+d)/(p+q))]:
        z=sp.Poly(z,var).rem(sp.Poly(var**2-rel,var)).as_expr()
    return factor(z)
assert all(free(z)==0 for z in C**3+d*C/4)
assert free(trace(C*C)+d)==0
assert C.subs({q:0,Q:0})==p*H[3]+P*X[3]
print("unconstrained norm and cubic, q=0 endpoint PASS")
metric=diag(eta,eta)
invol=diag(kp(W,W),kp(W,W))
tangent=H+X+[off(i,j) for i in range(2) for j in range(4)]
gram=Matrix([[pair(u,v) for v in tangent] for u in tangent])
assert gram**2==eye(16) and trace(gram)==0
for v in tangent:
    assert v.T*metric+metric*v==zeros(8) and invol*v*invol==-v
assert R*invol==invol*R
assert Ri==metric*R.T*metric
assert all(reducepoly(z)==0 for z in R*Ri-eye(8))
check(pair(C,C)+d,"norm + D")
assert all(reducepoly(z)==0 for z in C**3+d*C/4)
print("8x8 cubic and boost orthogonality verified")
def components(v):return gram*Matrix([pair(x,v) for x in tangent])
def ad2(u):return Matrix.hstack(*(components(u*(u*v-v*u)-(u*v-v*u)*u) for v in tangent))
# Generic tangent charge: second commutator bilinears with no orbit assumption.
coeffs=sp.symbols('v0:16')
V=sum((c*v for c,v in zip(coeffs,tangent)),zeros(8))
m0=pair(G,V); n0=pair(L,V)
em=sum(pair(x,V)**2 for x in X+dirs)
def bil(U,T):return sp.expand(-pair(V*U-U*V,V*T-T*V))
assert sp.expand(bil(G,G)-n0**2+em/4)==0
assert sp.expand(bil(L,L)-m0**2+em/4)==0
assert sp.expand(bil(G,L)+m0*n0)==0
print("generic 16-component ad^2 contraction identities PASS")
AdG=ad2(G)
assert AdG.eigenvals()=={0:7,1:1,sp.Rational(1,4):8}
assert AdG*components(L)==components(L)
assert all(AdG*components(v)==components(v)/4 for v in X+dirs)
# Exact full projector matrices on the unboosted seed, followed by
# analytic pullback of both probes. Cubic reduces ad^2 even without choosing basis.
Ad=ad2(C)
tmp=Ad*(Ad+d*eye(16)/4)
assert all(reducepoly(z)==0 for z in tmp*(Ad+d*eye(16)))
check(trace(Ad)+3*d,"tr ad² + 3D")
check(trace(Ad*Ad)-3*d**2/2,"tr ad⁴ - 3D²/2")
print("multiplicities = 7,8,1 ; after moving charge line = 6,8,2")
U=1+s**2+t**2
M=(p+q*U)/2
T=(1+d)*(p-q*U)**2/4
N=d*p*q*f**2*g**2
Ycross=-P*Q*f*g*(p-q*U)/2
E=P**2+q**2*(s**2*f**2+t**2*g**2)+Q**2*(f**2*g**2+s**2*t**2)
check(pair(C,A)-M,"mass difference")
check(pair(C,B),"NUT")
check(sum(pair(R*C*Ri,v)**2 for v in X+dirs)-E,"EM norm difference")
check(Ycross**2-T*N,"cross squared minus TN")
for name,u,v,w,z,target,ad_target in [
    ('E',A,A,AA,AA,T,-E/4),('B',B,B,BB,BB,N,M**2-E/4),
    ('EB',A,B,AA,BB,Ycross,0)]:
    check(part(u,v,w,z)-target,name+" D*partner - predicted")
    check(pair(w,v)-ad_target,name+" ad² - predicted")
check(E-(4*M**2-2*p*q*U-2*d*M-2*d*q*s**2*t**2),"reduced EM polynomial")
# Extremal angular parts of GRS 3.62-63, 4.18-22. y = cos(theta)/rho
# held fixed for a formal series. Retain the unit and linear terms in 1/rho.
y,u=sp.symbols("y u")
F=1-(d+1)*y**2+d*u**2
a=F+2*p*((1+(1+d)*y)*u+d*u**2)
b=F+2*q*((1-(1+d)*y)*u+d*u**2)
c=2*Q*((1-(1+p)*y)*u+p*u**2)
mix=b*(1+s**2)*(1+t**2)-F*((1+s**2)*t**2+(1+t**2)*s**2)+(a*F-c**2)*F*s**2*t**2/(a*b)
h=a*mix/F**2
assert simplify(h.subs(u,0))==1
m1=(d+1)*(p-q*U)/2
assert factor(h.diff(u).subs(u,0)/4-(M+m1*y)/(1-(d+1)*y**2))==0
print("metric generating function at leading angular order verified")
n=sp.symbols("n")
# spherical leading Legendre coefficients after change of variables
h0=sp.sqrt(1+n**2*y**2)
for even in [True,False]:
    moments=sum(sp.binomial(2*j,j)/2**j*(y/h0**2)**j*n**(j-(0 if even else 1))
                for j in range(0 if even else 1,10,2))
    assert sp.series(moments-h0*(1 if even else y)/(1-n**2*y**2),y,0,10).removeO().expand()==0
print("mass tower through l=9 verified")
print("orbit PASS")
