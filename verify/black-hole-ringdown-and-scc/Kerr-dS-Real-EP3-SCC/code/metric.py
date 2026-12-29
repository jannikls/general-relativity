"""Exact independent checks, standalone module. Run python3 -B metric.py."""
import sympy as sp
if not __debug__: raise RuntimeError
def zero(e):
    v=sp.cancel(e)
    assert v==0,v
def poly(coef,z):return sum(c*z**i for i,c in enumerate(coef))
r,u,h,a,M,Q,b,L,m,w,X=sp.symbols('r u h a M Q b L m w X')
D,B=sp.symbols('D B')
A=r**2+a**2
U=1-u**2
H=A-a**2*U
g=sp.zeros(4)
g[0,0]=(a**2*B-D)/H
g[0,3]=g[3,0]=a*(U*D-B*A)/(H*X)
g[3,3]=(B*A**2-D*(a*U)**2)/(H*X**2)
g[1,1],g[2,2]=H/D,H/B
inverse=g.inv(method='DM')
zero(-g.det()-(H/X)**2)
print('direct inverse t,r,u,phi (multiplied by rho^2)',(H*inverse).applyfunc(sp.factor))
dv=(r*r+a*a)*(1-h*r*r)-2*M*r+Q*Q
alpha=h*a*a
bv=U*(1+alpha*u*u)
Xv=1+alpha
coords=sp.symbols('t'),r,u,sp.symbols('phi')
t,_,_,phi=coords
R,S=sp.Function('R')(r),sp.Function('S')(u)
psi=sp.exp(sp.I*(m*phi-w*t))*R*S
flux=((H*inverse).applyfunc(sp.cancel)*sp.Matrix([psi.diff(y) for y in coords])/X).subs({B:bv,D:dv})
KG=X*sum(j.diff(y) for j,y in zip(flux,coords))/psi-b*h*H
K=A*w-m*a*X
J=a*w*U-m*X
zero(KG-(dv*R.diff(r)).diff(r)/R-K*K/dv+L+b*h*r*r
     -(bv*S.diff(u)).diff(u)/S-L+J*J/bv+b*alpha*u*u)
print('det, divergence and separated operators OK', dv,bv,K,J)
y=sp.Symbol('ri')
Om=a*X/A.subs(r,y)
ch=sp.Matrix([1,0,0,Om])
norm=(ch.T*g*ch)[0].subs({B:bv,D:dv})
Mh=sp.solve(dv.subs(r,y),M)[0]
zero(norm.subs(r,y).subs(M,Mh))
zero((norm.diff(r).subs(r,y)+dv.diff(r).subs(r,y)*H.subs(r,y)/(y*y+a*a)**2).subs(M,Mh))
x,c,f=sp.symbols('x c f')
d=x+c+1
roots=[-d,x,1,c]
dp=sp.expand(-h*sp.prod(r-j for j in roots))
Av=sum(t*t for t in roots)/2
Bv=x*c*d
zero(dp-dv.subs({Q**2:h*Bv-a*a,M:h*(1+x)*(x+c)*(1+c)/2})-r**2*(h*(Av+a*a)-1))
aa=2*f*Bv/(Av+sp.sqrt(Av**2+4*f*Bv))
zero(aa*(Av+aa)-f*Bv)
for j,prod in zip([x,1,c],[-(1-x)*(c-x)*(x+d),(1-x)*(c-1)*(1+d),-(c-1)*(c-x)*(c+d)]):
    zero(dp.diff(r).subs(r,j)-h*prod)
print('generator derivative, Vieta, kappas OK')
p=sp.Symbol('p')
for E,T,V,z in [(dv,K*K,-L-b*h*r*r,r),(bv,-J*J,L-b*alpha*u*u,u)]:
    zero(sp.limit(p*(p-1)+p*z*E.diff(z)/E+z**2*(T/E+V)/E,z,sp.oo)-p*(p+3)-b)
# independently derive W from endpoint interpolation and divide polynomials
z=sp.Symbol('z')
I=sp.I
Y=sp.cancel(dp/(r-1))
F=2*I*K.subs(r,1)/Y.subs(r,1)
Wr=I*K-F*Y
zero((Wr+I*K).subs(r,1))
for j in (-d,x,c):zero((Wr-I*K).subs(r,j))
# retain F as dummy and check modulo event relation
F0=sp.Symbol('F')
Wr=I*K-F0*Y
zero(Wr**2+K**2+F0*Y*(Wr+I*K))
q=sp.Poly((Wr+I*K).subs(r,1+z),z)
zero(q.nth(0).subs(F0,F))
V=Wr.diff(r).subs(r,1+z)-F0*sp.div(q,sp.Poly(z,z))[0].as_expr()-L-b*h*(1+z)**2
yy=[-h*(1-x)*(1-c)*(1+d),-h*((1-x)*(1-c)+(2-x-c)*(1+d)),-h*(3-x-c+d),-h]
zero(poly(yy,z)-Y.subs(r,z+1))
iq=[I*K.subs(r,1),2*I*w,I*w,0]
ww=[j-F0*k for j,k in zip(iq,yy)]
zero(poly([(j+1)*yy[j]+2*ww[j] for j in range(4)],z)-(dp.diff(r)+2*Wr).subs(r,1+z))
zero(V-poly([(j+1)*ww[j+1]-F0*(ww[j+1]+iq[j+1]) for j in range(3)],z)+L+b*h*(z+1)**2)
e,n=sp.symbols('sqrt_alpha abs_m')
for sign in [-1,0,1]:
    mm=sign*n
    N=abs(sign)*n
    j=a*w-mm*(1+e**2)
    T=-I*e*(a*w-mm*e**2)
    v,l=T-N,-T-N*e**2
    W=u*(v+l*u**2)
    E=U*(1+e**2*u**2)
    for o in (1,-1):zero((W-E.diff(u)*N/2).subs(u,o))
    zero(E.diff(u)+2*W-2*u*(e**2-1+v)-u**3*(-4*e**2+2*l))
    V=L+v-j**2+u**2*(3*l+v*v+2*j*a*w+j*j*(e**2-1)-b*e**2)
    zero(E*(V-W.diff(u)-L+b*e**2*u**2)-W**2+(j-a*w*u**2)**2)
print('infinity, radial and angular polynomial coefficients OK')
# indicial and recurrent polynomials by formal derivative coefficient extraction
H=sp.Symbol('step')
Y=sp.symbols('y0:5')
P=sp.symbols('p0:4')
V=sp.symbols('v0:3')
coef=sp.symbols('c0:14')
g=poly(coef,z)
for singular in (0,1):
    E=z**singular*poly(Y[:5-singular],z)
    op=(E.subs(z,H*z)*g.diff(z,2)+H*poly(P,H*z)*g.diff(z)+H**2*poly(V,H*z)*g).expand()
    def at(a,i):return a[i] if i>=0 else 0
    for n in range(2-singular,len(coef)):
        zero(op.coeff(z,n-2+singular)/H**singular-sum(H**k*coef[n-k]*((n-k)*((n-k-1)*Y[k]+at(P,k-1+singular))+at(V,k-2+singular)) for k in range(min(n+1,5-singular))))
# nonaffine algebra at pole, retain general coefficients
o,j,k,nu=sp.symbols('o j k nu')
y=(o+e*z)/(1+z)
AA=sp.cancel(Y[4]*sp.prod(y-r0 for r0 in [o,e,j,k])/y.diff(z)**2)
PP=sp.cancel((1+z)*(poly(P,y)-AA*y.diff(z,2))/y.diff(z))
VV=sp.cancel((1+z)**2*poly(V,y))
num=nu*(nu-1)*AA+nu*PP+VV
zero(num.subs(z,-1)-(o-e)**2*(nu*(nu+1)*Y[4]-nu*P[3]+V[2]))
assert [sp.degree(q,z) for q in [(1+z)*AA,PP+2*nu*AA,sp.cancel((num-num.subs(z,-1))/(1+z))]]==[4,3,2]
print('singular, ordinary and nonaffine recurrences OK')
