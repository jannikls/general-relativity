"""Check the supplied solution itself, in a function field. No package imports, linear solve or interpolation."""
from field4 import *
import sympy as sp,json
from math import factorial
from functools import cache
if not __debug__:raise SystemExit(2)
data=json.load(open('independent/constants.json'))
def matrix(A):return sp.Matrix(A).applyfunc(sp.Rational)
B=list(map(matrix,data['basis']))
def col(A):return A.reshape(49,1)
L=sp.Matrix.hstack(*map(col,B))
pick=list(L.T.rref()[1])
inv=L[pick,:].inv()
def coords(A):
    y=inv*col(A)[pick,:]
    assert L*y==col(A)
    return list(map(lambda x:Q(str(x)),y))
C={(i,j):[(r,c) for r,c in enumerate(coords(B[i]*B[j]-B[j]*B[i])) if c] for i in range(14) for j in range(i)}
x,y=variables('x','y')
class V(tuple):
    def __add__(a,b):return V(t+u for t,u in zip(a,b))
    def __neg__(a):return V(-t for t in a)
    def __sub__(a,b):return a+(-b)
    def __mul__(a,b):return V(t*b for t in a)
    def __truediv__(a,b):return a*(R(1)/b)
    def __matmul__(a,b):
        w=[R()]*14
        for (i,j),terms in C.items():
            if terms:
                det=a[i]*b[j]-a[j]*b[i]
                if det:
                    for k,v in terms:w[k]+=det*v
        return V(w)
def vec(m):return V(map(R,coords(matrix(m))))
zero=V([R()]*14)
H,T,f,v,F=[vec(data[k]) for k in ('hp','hB','fb','v','Fm')]
A=list(map(vec,data['plus']))
Y=list(map(vec,data['gauge']))
def pairing(Z):
    Zm=sum((b*sp.Rational(str(z.a[0,0]/z.b[0,0])) for b,z in zip(B,Z)),sp.zeros(7))
    w=[Q(str(sp.trace(b*Zm))) for b in B]
    return lambda U:sum((u*c for u,c in zip(U,w)),R())
tr=pairing(H)
assert not tr(H)-4
low=(H-T@H)/2
up=H-low
phiTrace=pairing(F)
def orbit(t):
    U=v
    for i in [3,2,1]:U=v+(f@U)*(t/(8*i))
    assert not any(T@U-U)
    return U
a,b=orbit(x),orbit(y)
kappa=(a@b)[13]
G=a*(2*b[13]/kappa)
J=b*(-2*a[13]/kappa)
m,n=tr(G)/8,tr(J)/8
M=m+n
assert not (4*(x-y)**2*M-3*(1+x*y)**2+(x-y)**2)
assert not (G+J)[13] and not (G+(G@J)/2)[13]
z0=(m-n)/(2*M)
gap=tr(G)*(1-2*z0)/phiTrace(G@J)
assert not gap*phiTrace(G@J)-tr(J)*(1+2*z0)
delta=(x-y)/8
beta=(b[13]*tr(a)-a[13]*tr(b))/delta
values={}
for key,co in json.load(open('sectors/data/twocentre_solution_numerators.json')).items():
    ii,jj={'p':(2,2),'b':(7,2),'D':(6,3),'k0':(6,1),'k1':(6,0),'d':(3,3),'x':(4,2),'K':(8,3)}[key[:2] if key[0]=='k' else key[0]]
    val=R()
    for ij,w in co.items():
        i,j=map(int,ij.split(','))
        val+=x**i*y**j*Q(w)/8**(i+j)
    val/=delta**ii*beta**jj
    if key[0]=='x':val/=tr(a if key[1]=='1' else b)
    values[key]=val
def slot(name,basis=A):return sum((z*values.get(name+str(i),0) for i,z in enumerate(basis)),zero)
# Check every supplied primitive using the product polarization of the Laplacian.
r,s,c=sp.symbols('r s c')
z=(s**2-r**2)/2
func={'z':z,'A':(3*z**2-(s**2+r**2)/2+sp.Rational(1,4))/2,'1':sp.Integer(1),'u':1/r,'v':1/s}
def lap(h):
    return sp.diff(h,r,2)+2*sp.diff(h,r)/r+sp.diff(h,s,2)+2*sp.diff(h,s)/s+(r*r+s*s-1)/(r*s)*sp.diff(h,r,s)
prim={}
for name,rows in data['particular'].items():
    tag,what=name.split('_')
    h=func[tag]
    source={'uu':h/r**4,'vv':h/s**4,'uv':h*lap(1/r/s)/2,'w':(lap(h/s)/r-lap(h/r)/s)/2}[what]
    w=sum((sp.Rational(b)*r**i*s**j for i,j,b in rows),sp.Integer(0))
    assert sp.cancel(lap(w)-source)==0
    prim[tag,what]=w
print(len(prim),'Laurent derivatives checked')
phis=[F*values['phi1'],F*(values['phi1']+gap)]
lower={'A':low,'z':low*(-2*z0),'1':low*z0**2,'u':G@phis[0],'v':J@phis[1]}
def group(terms):
    out={}
    for h,Z in terms:
        for term in sp.Add.make_args(sp.expand(h)):
            w,(i,j)=term.as_coeff_exponent(r)[0],(int(term.as_powers_dict()[r]),int(term.as_powers_dict()[s]))
            out[i,j]=out.get((i,j),zero)+Z*Q(str(term/r**i/s**j))
    return out
minus=group([(func[k],v) for k,v in lower.items()])
terms=[(func['A'],up),(z,slot('k1')-up*(2*z0)),(1,slot('k0')+up*z0**2),(1/r,slot('b1')),(1/s,slot('b2')),((z-sp.S.Half)/r**3,slot('D1')),((z+sp.S.Half)/s**3,slot('D2'))]
for k,U in lower.items():
    # Jacobi replaces the antisymmetric triple bracket
    X=G@(J@U);Y0=J@(G@U)
    for tag,Z in zip(('uu','vv','uv','w'),[G@(G@U),J@(J@U),X+Y0,X-Y0]):
        terms.append((prim[k,tag],Z/4))
plus=group(terms)
@cache
def coeff(p,i):
    if i<0:return sp.Integer(0)
    if i==0:return sp.Integer(1)
    return sp.expand(((p-2*i+2)*c*coeff(p,i-1)+(p-i+2)*coeff(p,i-2))/i)
@cache
def project(a,b,j):
    poly=sp.Poly(a*b*sp.legendre(j,c),c)
    return sum((Q(str(u))*Q(2*j+1,d+1) for (d,),u in poly.terms() if d%2==0),Q(0))
def read(field,place,p,l):
    total=zero
    for (i,j),Z in field.items():
        if place==0:
            deg=i+j-p
            w=sum(((z0-R(1)/2)**k*(z0+R(1)/2)**(deg-k)*project(coeff(i,k),coeff(j,deg-k),l) for k in range(deg+1)),R())
        else:
            e,f=(i,j) if place==1 else (j,i)
            w=project(coeff(f,p-e),1,l)*(3-2*place)**max(0,p-e)
        if w:total+=Z*w
    return total
num=0
def check(name,v):
    global num
    assert not any(v),name
    num+=len(v)
    print(name,len(v),'zeros, cumulative',num)
for j in (0,1):check('infinity '+str(j),read(plus,0,j,j))
for i,(charge,other) in enumerate([(G,J),(J,G)],1):
    phi=phis[i-1]
    xi=(read(minus,i,0,0)-other@phi)/2
    xi0=slot('x'+str(i),Y)
    dz=values['dz'+str(i)]
    # Evaluate regular-orbit polynomials at four integer arguments and take finite differences.
    def regular(w):
        A0=other+charge*w
        return A0@(xi0+A0@(xi/4+(A0@phi)/24))
    a0=regular(0)
    a2=(regular(1)+regular(-1))/2-a0
    a3=(regular(2)-regular(-1)-(regular(1)-a0)*3)/6
    a1=(regular(1)-regular(-1))/2-a3
    for p,l,w in [(-3,0,zero),(-2,0,a2),(-2,1,charge*dz),(-1,0,a1)]:
        check((i,p,l),read(plus,i,p,l)-w)
    xp=(read(plus,i,0,0)-a0+other*((2*i-3)*dz))/2
    check(('charge',i),((charge+(charge@other)/2)@(phi+xi+xi0+xp))[9:])
check('COM',[m*values['dz1']+n*values['dz2']])
assert num==151
K=tr(read(plus,0,-3,2)+read(minus,0,-3,2))/4
assert not K-values['K']
D=1/M
p=(3*x*x-1)*(3*y*y-1)*D/(4*(x-y)**2*(1+x*y))
assert not 9*D*m*n/M**2-p*(4+D)*(3*p+2*D-1)
def Fpoly(D,p):
    return (9*(7*D-16)*(4+D)*(3*p+4*D-2)*p*p
        +3*p*((((44*D+140)*D-159)*D+320)*D-64)
        +2*D*((((16*D+112)*D+105)*D+91)*D-26))
assert not 243*K*D**4-(4+D)*p*Fpoly(D,p)
print('151/151 independent symbolic substitution, mass product, response, K/(2 M^5) exact')
