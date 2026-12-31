"""Use the two Killing fields to compute 4D Ricci by block reduction."""
import sympy as s
if not __debug__: raise RuntimeError("Enable assertions")
r,x,E=s.symbols('rho x E')
p=1-x*x
f=1+r*r
Y=(3*x*x-1)/2
def functions(names): return [s.Function(a)(r) for a in names.split()]
N,L,R,w,v=functions('N L R w v')
P,G,g=s.symbols('P G g',positive=True)
def zero(z):
    if isinstance(z,s.MatrixBase):
        for a in z:zero(a)
    else:
        z=s.factor(z)
        assert not z,z
def der(m,i):return m.diff((r,x)[i])
def coeff(y,k):
    if isinstance(y,s.MatrixBase):return y.applyfunc(lambda z:coeff(z,k))
    return s.expand(y).coeff(E,k)
def tr(y):
    if isinstance(y,s.MatrixBase):return y.applyfunc(tr)
    t=s.expand(y)
    return sum(s.factor(t.coeff(E,k))*E**k for k in range(3))
def add(terms):return sum(terms,s.zeros(2))
def fiber(H,U,b,J):
    # Ricci in the two Killing directions. J = sqrt(-det g)
    return tr(add((tr(b[i]*tr(der(H,i)*U)*der(H,i))-
              tr(der(tr(J*b[i]*der(H,i)),i)*invJ))/2 for i in range(2)))
def maxwell(U,b,J,A):
    return tr(sum((der(tr(J*b[i]*tr(U*der(A,i))),i) for i in range(2)),s.zeros(2,1)))
# Exact stationary fiber and radial functions, no field equations for background
H=s.Matrix([[-N**2+R**2*p*E**2*w**2,-R**2*p*E*w],[-R**2*p*E*w,R**2*p]])
U=H.inv().applyfunc(s.factor)
b=[1/L**2,p/R**2]
J=N*L*R**2
invJ=1/J
A=s.Matrix([E*P*x*v,-P*x])
Ric=fiber(H,U,b,J)
Kmix=coeff(U*Ric,1)[0,1]
zero(Kmix+p*(R**4*w.diff(r)/N/L).diff(r)/(2*J))
flux=maxwell(U,b,J,A)
zero(coeff(flux[0],1)+P*x*((R**2*v.diff(r)/N/L).diff(r)-2*L*(v-w)/N))
Tmix=coeff(U*add(b[i]*der(A,i)*der(A,i).T for i in range(2)),1)[0,1]/g**2
zero(Tmix-P**2*p*(v-w)/(R*N*g)**2)
C=R**4/(6*G*N*L)
D=4*s.pi*P**2*R**2/(3*g**2*N*L)
B=8*s.pi*P**2*L/(3*g**2*N)
def angle(z):return 2*s.pi*s.integrate(s.factor(z),(x,-1,1))
zero(angle(J*(Kmix/(8*s.pi*G)-Tmix))+(C*w.diff(r)).diff(r)-B*(w-v))
zero(angle(coeff(flux[0],1)*P*x/g**2)+(D*v.diff(r)).diff(r)-B*(v-w))
zero(angle(-R**4*p*w.diff(r)/(16*s.pi*G*N*L)-P**2*x*x*R**2*v.diff(r)/(g**2*N*L))+C*w.diff(r)+D*v.diff(r))
print('arbitrary N,L,R mixed Ricci, Maxwell, integrated forces and charge PASS')
# Direct check of work identity and independent finite spectral sum.
a,c,j,h,t,m=s.symbols('a c j h t m')
# h = electric displacement, t = Psi gradient. Product derivative of boundary flux.
wr,ar=s.symbols('wr ar')
zero(-wr*(-c*wr)-w*(j-h*t)+ar*h+a*m - (c*wr**2+(ar+w*t)*h-w*j+a*m))
q,S,T=s.symbols('q S T',positive=True)
k=s.symbols('k',integer=True)
j0=(q-1)/2
zero(s.summation((k-j0)**2,(k,0,q-1))-q*(q*q-1)/12)
zero(m*w+q*(w-v)*(-2*m/(q+1))/2-m*(w+q*v)/(q+1))
# finite Fourier sea on a ring. For shift k, there are k crossing pairs.
for size in (6,13,35):
    response=0
    for direction in (-1,1):
        for i in range(-size,size):
            for j in range(-size,size):
                if direction*(2*i+1)<0<direction*(2*j+1) and abs(i-j) in (1,3,6):
                    response+=2*s.Rational(abs(i-j)**2,abs(i-j))
    # potential sum 2*k*cos(k theta), energy unit 2pi/T
    assert response==4*(1+9+36)
print('product rule, LLL coefficients and Fourier sea PASS')
# Product throat through order E^2. Inverse formed from orthogonal one-forms.
n0,n2,l0,l2,k0,k2,d2,z=functions('n0 n2 l0 l2 k0 k2 d2 z')
n=n0+Y*n2
l=l0+Y*l2
k=k0+Y*k2
d=p*d2
one=s.Matrix([[1,0],[-E*w,1]])
H=tr(one.T*s.diag(-f*(1+2*E**2*n),p*(1+2*E**2*(k-d)))*one)
U=tr(one.inv()*s.diag(-(1-2*E**2*n)/f,(1-2*E**2*(k-d))/p)*one.inv().T)
b=[f*(1-2*E**2*l),p*(1-2*E**2*(k+d))]
base=[(1+2*E**2*l)/f,(1+2*E**2*(k+d))/p]
J=1+E**2*(n+l+2*k)
invJ=2-J
A=s.Matrix([E*x*v,-x+E**2*x*p*z])
zero(tr(H*U)-s.eye(2))
zero(tr(H.det()*base[0]*base[1]+J**2))
M=maxwell(U,b,J,A)
zero(coeff(M[0],1)+x*(v.diff(r,2)-2*(v-w)/f))
zero(coeff(M[1]-E*w*M[0],2)-x*((f*z.diff(r)).diff(r)-6*z-3*(n2+l2-2*k2)-v.diff(r)*w.diff(r)))
zero(coeff(M[0],2))
zero(coeff(M[1],1))
zero(coeff(M,0))
print('Maxwell including horizontal magnetic current PASS')
# Ricci of diagonal base from Gaussian curvature in orthogonal coordinates
# logb for sqrt(det base) contains minus signs on the background
logb=[-r/f+E**2*(l+k+d).diff(r),x/p+E**2*(l+k+d).diff(x)]
logH=[r/f+E**2*(n+k-d).diff(r),-x/p+E**2*(n+k-d).diff(x)]
curv=tr(-b[0]*b[1]*sum(der(base[1-i],i).diff((r,x)[i])-logb[i]*der(base[1-i],i) for i in range(2))/2)
def Rbase(i,j):
    conn=sum(tr(b[h]*((int(i==h)*der(base[i],j)+int(j==h)*der(base[j],i)-int(i==j)*der(base[i],h))/2))*logH[h] for h in range(2))
    mix=(tr(U*der(H,i))*tr(U*der(H,j))).trace()/4
    return tr(int(i==j)*curv*base[i]-der(logH[i],j)+conn-mix)
# F_{aI} = partial_a A_I. At R_e=P=1 the trace-reversed Maxwell coupling is 2.
F2=tr(2*sum(b[i]*(der(A,i).T*U*der(A,i))[0] for i in range(2)))
Ein=tr(fiber(H,U,b,J)-2*add(b[i]*der(A,i)*der(A,i).T for i in range(2))+H*F2/2)
Ein=tr(one.inv().T*Ein*one.inv())
zero(coeff(Ein,0))
zero(coeff(Ein[0,1],1)-p*(f*w.diff(r,2)-4*(w-v))/2)
zero(coeff(Ein[0,1],2))
def baseeq(i,j):
    out=tr(Rbase(i,j)-2*(der(A,i).T*U*der(A,j))[0]+int(i==j)*base[i]*F2/2)
    zero(coeff(out,0))
    zero(coeff(out,1))
    return coeff(out,2)
checks=[coeff(Ein[0,0],2)/f,f*baseeq(0,0),p*baseeq(1,1),coeff(Ein[1,1],2)/p,baseeq(0,1)/x]
T=f*n.diff(r,2)+r*(3*n.diff(r)-l.diff(r)+2*k.diff(r))+4*k-2*l-(6*n2+4*z)*Y
B=-(f*k.diff(r)).diff(r)+2*k+(6*k2+8*d2-4*z)*Y
W=p*w.diff(r)**2/2
V=x*x*v.diff(r)**2
D=p*(v-w)**2/f
S=n2+l2
expected=[T-W-V-D,-T-2*f*k.diff(r,2)+6*(l2-n2)*Y+W+V-D,
    B-(f*d.diff(r)).diff(r)+3*(2*x*x-1)*S-V+D,
    B+(f*d.diff(r)).diff(r)+3*x*x*S-W-V-D,
    -4*d2.diff(r)-3*k2.diff(r)-3*n2.diff(r)+2*z.diff(r)+(3*r*(l2-n2)+2*(v-w)*v.diff(r))/f]
for i,y in enumerate(checks):
    zero(y-expected[i])
    print('Einstein horizontal projection',i+1,'PASS')
# Test reduced equations by substitution in the raw results, including Ward identities.
a=s.Symbol('a_s')
H0=s.Function('H0')(r)
d0=(v-w)**2/f
As=a*v**2/f
s2=(2*d0+w.diff(r)**2/2)/3
K=(8*k2+3*s2-4*z-2*v.diff(r)**2/3+w.diff(r)**2/6-2*r*k2.diff(r))/f
Z=(6*z+3*s2-6*k2+v.diff(r)*w.diff(r)-a*v*(v-w)/f-2*r*z.diff(r))/f
dl=(2*f*K+4*(As-d0)/3)/6
mk=-(2*d0+As)/(3*f)
mh=2*((As+w.diff(r)**2+v.diff(r)**2+2*d0)/3-2*r*k0.diff(r)-4*k0)
repl={n0:H0/(2*f),l0:-H0/(2*f),d2:0,n2:(s2-dl)/2,l2:(s2+dl)/2}
def reduce(expr):
    expr=expr.xreplace(repl).doit()
    for field,rhs in [(H0,mh),(k0,mk),(k2,K),(z,Z),(w,4*(w-v)/f),(v,(2*(v-w)+a*v)/f)]:
        for i in (3,2):
            expr=expr.xreplace({field.diff(r,i):rhs.diff(r,i-2)})
    return s.factor(expr)
I=-f*mk-2*r*k0.diff(r)+2*k0-v.diff(r)**2/3-w.diff(r)**2/6
zero(reduce(I.diff(r)))
for i,y in enumerate(checks):
    zero(reduce(y-[x*x*As,x*x*As,I,I,0][i]))
zero(reduce(coeff(M[1]-E*w*M[0],2)+x*a*v*(v-w)/f))
print('full reduced substitution and monopole first integral PASS')
Z+=a*v*(v-w)/f**2
for i in [4,0]:
    defect=reduce(checks[i]-(0 if i==4 else x*x*As))
    print("omitting magnetic current in reduced system, equation",i+1,":",defect)
    if i==4: zero(defect)
    else: zero(defect-2*Y*a*v*(v-w)/(3*f))
print("PASS")
