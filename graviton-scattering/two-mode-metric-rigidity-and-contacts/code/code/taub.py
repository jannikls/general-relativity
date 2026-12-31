"""Coordinate second variation at orders 4 and 3. No frequency fitting.
t,r,x,y at the axis. Move covectors off axis by the stationary coframe.
All coefficients are in Q(i)(m,n,r)."""
import sympy as s
from itertools import combinations,product
from functools import lru_cache
I=s.I
r,m,n=s.symbols('r m n',real=True)
x,y=s.symbols('x y')
rho=r*r+n*n
f=-2*m*r/rho
D=range(4); pairs=list(combinations(D,2))
theta=s.Matrix([1,0,-n*y,n*x])
g=s.diag(0,1/f,rho,rho)-f*theta*theta.T
def simp(a):return s.factor(s.cancel(a))
def at(a):return simp(a.subs({x:0,y:0}))
G=g.applyfunc(at); ig=G.inv().applyfunc(simp)
assert simp(G.det()+rho**2)==0
coords=[s.Symbol('t'),r,x,y]
@lru_cache(None)
def dg(a,b,*ii):return at(s.diff(g[a,b],*(coords[j] for j in ii)))
def conn(d):
    return {(a,b,c):(d(a,b,c)+d(a,c,b)-d(b,c,a))/2 for a,b,c in product(D,repeat=3)}
gam=conn(dg)
def op(entry):
    return s.Matrix(6,6,lambda i,j:entry(*pairs[i],*pairs[j])*ig[pairs[j][0],pairs[j][0]]*ig[pairs[j][1],pairs[j][1]])
def linear(d):return op(lambda a,b,c,e:(d(a,e,b,c)+d(b,c,a,e)-d(a,c,b,e)-d(b,e,a,c))/2)
def square(A,B):return op(lambda a,b,c,d:sum(ig[j,j]*(A[j,b,c]*B[j,a,d]-A[j,b,d]*B[j,a,c]) for j in D))
def split(R):
    def val(a,b,c,d):
        if a==b or c==d:return 0
        return (1 if (a<b)==(c<d) else -1)*R[pairs.index(tuple(sorted((a,b)))),pairs.index(tuple(sorted((c,d))))]*G[c,c]*G[d,d]
    ric=s.Matrix(4,4,lambda i,j:sum(ig[k,k]*val(k,i,k,j) for k in D))
    scal=(ig*ric).trace()
    S=ric-scal*G/4
    W=R-op(lambda a,b,c,d:(G[a,c]*S[b,d]-G[b,c]*S[a,d]-G[a,d]*S[b,c]+G[b,d]*S[a,c])/2)-scal*s.eye(6)/12
    return W.applyfunc(simp), (ig*S*ig).applyfunc(simp),simp(scal)
C,S,R=split((linear(dg)+square(gam,gam)).applyfunc(simp))
assert S==s.zeros(4) and R==0
star=s.Matrix(6,6,lambda i,j:rho*s.LeviCivita(*pairs[i],*pairs[j])*ig[pairs[j][0],pairs[j][0]]*ig[pairs[j][1],pairs[j][1]])
assert (star**2+s.eye(6)).applyfunc(simp)==s.zeros(6)
P=(star*C).applyfunc(simp)
assert (P-C*star).applyfunc(simp)==s.zeros(6)
print("Weyl endomorphism",C,flush=True)
tr=lambda a:simp(a.trace())
U,V,J,L=4*tr(C*C),4*tr(P*C),tr(C*C*C),tr(P*C*C)
print('U,V,J,L',U,V,J,L,flush=True)
@lru_cache(None)
def variation(side,slot):
    v=list(map(s.sympify,[0,0,1,side*I]))
    if slot in ('F','Fr'):
        A=conn(lambda a,b,i:v[a]*v[b]*int(i==int(slot=='Fr')))
        M=square(A,gam)+square(gam,A)
    else:
        M=linear(lambda a,b,i,j:v[a]*v[b]*int(tuple(sorted((i,j)))==slot))
    return split(M)
def css(B,A,E):
    return 2*sum(B[i,j]*G[c,c]*G[d,d]*(A[a,c]*E[b,d]-A[a,d]*E[b,c]+E[a,c]*A[b,d]-E[a,d]*A[b,c]) for i,(a,b) in enumerate(pairs) for j,(c,d) in enumerate(pairs) if B[i,j]!=0)
@lru_cache(None)
def bil(a,b):
    # mixed Hessian in ordered basis U,V,J,L,S^2,CSS,*CSS
    W,A,t=variation(-1,a); Z,E,q=variation(1,b)
    M=W*Z+Z*W
    # Mixed variation of S^ac W_abcd H^bd for a diagonal background
    # H^bd = nabla^b nabla^d scalar, decomposed on the 3 diagonal blocks.
    extras=[]
    for O in (s.eye(6),star):
        for inds in [(0,),(1,),(2,3)]:
            H=s.diag(*(int(i in inds) for i in D))
            extras.append((css(O*W,E,H)+css(O*Z,A,H))/2)
    return s.Matrix([4*M.trace(),4*(star*M).trace(),3*(C*M).trace(),3*(P*M).trace(),2*(A*G*E*G).trace(),css(C,A,E),css(P,A,E),*extras]).applyfunc(simp)
T=(0,0); B=(0,1); X=(0,2); Y=(0,3)
# Coefficient of partial_t^4, of partial_t^3, of radial derivative of a multiplier
b4=bil(T,T); br=bil(B,T)
assert all(variation(sign,T)[2]==0 for sign in (-1,1))
b3=bil(T,'F')-bil('F',T)+(rho*br).diff(r)/rho+n*(bil(Y,X)-bil(X,Y))
for j in (2,3):
    b3+=I*n*(bil((j,j),T)+bil(T,(j,j))+bil((0,j),(0,j)))
out4=(-rho**2*b4/4).applyfunc(simp)
out3=(-I*rho**2*b3/4).applyfunc(simp)
outd=(-I*rho**2*br/4).applyfunc(simp)
print('basis      w^4, w^3, d multiplier',flush=True)
for nm,a,b,c in zip(['U','V','J','L','SS','CSS','DSS'],out4,out3,outd):print(nm,a,b,c,flush=True)
def box(z):return simp(s.diff(rho*f*s.diff(z,r),r)/rho)
def col(*entries):
    v4=v3=0
    for j,k in entries:
        v4+=out4[j]*k
        v3+=out3[j]*k+outd[j]*s.diff(k,r)
    return [simp(v4),simp(v3)]
ev=col((2,1),(5,-s.Rational(3,4)));od=col((3,1),(6,-s.Rational(3,4)))
print('tuned',ev,od,flush=True)
def point(v,h,k,l):return [simp(z.subs({m:h,n:k,r:l})) for z in v]
for h,k,l in [(-s.Rational(1,2),0,1),(-1,0,2),(-s.Rational(1,2),s.Rational(1,2),1),(-s.Rational(1,2),s.Rational(1,3),1)]:
    print('sample',h,k,l,point(ev,h,k,l),point(od,h,k,l),flush=True)
assert not any(F.has(s.Float) for F in [*out3,*out4,*outd])
half=s.Rational(-1,2)
assert point(ev,half,s.Rational(1,2),1)==[0,s.Rational(216,125)]
assert point(od,half,0,1)==[0,s.Rational(-9,4)]
assert point(ev,half,s.Rational(1,3),1)==[0,s.Rational(243,125)]
assert point(ev,half,0,1)==point(ev,-1,0,2)==[0,0]
assert point(od,half,s.Rational(1,2),1)==[0,s.Rational(63,125)]
assert point(od,half,s.Rational(1,3),1)==[0,-s.Rational(567,1000)]
assert point(od,-1,0,2)==[0,s.Rational(-9,32)]
assert (4*out4[2:4,0]-3*out4[5:7,0]).applyfunc(simp)==s.zeros(2,1)
a8=[col((0,2*U)),col((0,V),(1,U)),col((1,2*V)),col((4,U)),col((4,V))]
print('weight 8 Taub (E convention)',[point(v,half,0,1) for v in a8])
assert point(a8[0],half,0,1)==[-24,0]
assert point(a8[1],half,0,1)==[0,-144]
assert point(a8[0],-1,0,2)==[-s.Rational(3,2),0]
assert point(a8[1],-1,0,2)==[0,-s.Rational(9,2)]
assert all(simp(v)==0 for v in col((0,2*U),(4,-4*U)))
assert [point(v,half,1,1) for v in a8[:3]]==[[0,0],[6,-24],[0,36]]
bU,bV=box(U),box(V)
a10=[col((i,F),(j,H)) for i,H in [(0,U),(1,V)] for j,F in [(2,J),(3,L)]]
a10.extend([col((0,-2*bU)),col((0,-bV),(1,-bU)),col((1,-2*bV))])
ri=[col((4,J)),col((4,L))]+[col((j,k)) for k in (U,V) for j in (5,6)]+[col((4,-bU)),col((4,-bV))]
def mixed(j,h):
    hh=[(s.diff(h,r,2)*int(a==1)-ig[1,1]*gam[1,a,a]*s.diff(h,r))*ig[a,a]**2 for a in range(3)]
    return col(*[(7+3*j+i,z) for i,z in enumerate(hh)])
extra=[mixed(j,h) for j in (0,1) for h in (U,V)]
print('extra H columns',extra,flush=True)
ratio=simp(out3[4]/out4[4])
assert all(simp(v[1]-ratio*v[0])==0 for v in ri)
def polyrows(cols):
    # Clearing a common denominator over Q[m,n,r] gives an exact all-point test
    def polys(row):
        ds=s.lcm([s.denom(s.cancel(k)) for k in row])
        ps=[s.Poly(s.cancel(k*ds),m,n,r) for k in row]
        return [[p.coeff_monomial(mon) for p in ps] for mon in sorted(set().union(*(p.monoms() for p in ps)))]
    return s.Matrix(sum((polys(row) for row in zip(*cols)),[]))
def check(name,M,k,rotate=False):
    if rotate:M=M.col_join(s.Matrix([[int(j in (4,6)) for j in range(M.cols)]]))
    ker=M.nullspace()
    proj=s.Matrix([v[:k] for v in ker]) if ker else s.zeros(0,k)
    v=proj.rref()[0]
    print(name,'shape',M.shape,'rank',M.cols-len(ker),'projected nullity',proj.rank(),'basis',v[:proj.rank(),:].tolist(),flush=True)
    return proj.rank()
import json
matrices={}
for name,cols,k in [('octic',a8,3),('bare',a10,7),('eight',a10+ri,7),('twelve',a10+ri+extra,7),('allSS',[[simp(c[1]-ratio*c[0])] for c in a10+extra],7)]:
    M=polyrows(cols)
    matrices[name]=[[str(z) for z in row] for row in M.tolist()]
    d=check(name,M,k)
    if name in ['eight','twelve']:print('kernel', [list(v) for v in M.nullspace()])
    if name=='octic':assert d==1 and M*s.Matrix([1,0,0,-4,0])==s.zeros(M.rows,1)
    if name=='bare':
        assert d==0
        check('Taub alone',polyrows([[z.subs(n,0) for z in col0] for col0 in cols]),7)
    if name=='eight':
        assert d==1 and M*s.Matrix([0,0,0,0,1,0,0]+[0]*6+[-4,0])==s.zeros(M.rows,1)
    if k==7:
        q=check(name+' + rotating',M,k,True)
        assert q==(2 if name in ('twelve','allSS') else 0)
# Recover entire top two homogeneous differential orders by tilting dt -> dt + p dr.
# F includes a first-order r slot as well as a first-order t slot.
def bilinear(A,B):
    return sum((x*y*bil(i,j) for i,x in A.items() for j,y in B.items()),s.zeros(13,1))
def vector(h,k,l):
    vals={m:h,n:k,r:l}
    def sub(v):return v.xreplace(vals)
    return sub
def tilt(p):
    t={(0,0):1,(0,1):p,(1,1):p**2}
    g1={'F':1,'Fr':p}
    radial={(0,1):1,(1,1):2*p}
    u={(0,2):1,(1,2):p};v={(0,3):1,(1,3):p}
    D=bilinear(radial,t)
    Z=bilinear(t,g1)-bilinear(g1,t)+(rho*D).diff(r)/rho+n*(bilinear(v,u)-bilinear(u,v))
    for j,w in ((2,u),(3,v)):
        ii={(j,j):1}
        Z+=I*n*(bilinear(ii,t)+bilinear(t,ii)+bilinear(w,w))
    return (-rho**2*bilinear(t,t)/4,-I*rho**2*Z/4,-I*rho**2*D/4)
def weights():
    for i,H in [(0,U),(1,V)]:
        for j,F in [(2,J),(3,L)]:yield {i:F,j:H}
    yield {0:-2*bU};yield {0:-bV,1:-bU};yield {1:-2*bV}
    yield {4:J};yield {4:L}
    for k in (U,V):
        for j in (5,6):yield {j:k}
    yield {4:-bU};yield {4:-bV}
    for j in (0,1):
        for h in (U,V):
            yield {7+3*j+a:(s.diff(h,r,2)*int(a==1)-ig[1,1]*gam[1,a,a]*s.diff(h,r))*ig[a,a]**2 for a in range(3)}
def weightmat():
    W=s.zeros(13,19)
    for j,d in enumerate(weights()):
        for i,k in d.items():W[i,j]=k
    return W
W=weightmat()
A=s.Matrix(matrices['twelve']).applyfunc(s.sympify)
A=A.col_join(s.Matrix([[int(j in (4,6)) for j in range(19)]]))
print("mixed derivatives, added to all-point frequency conditions and rotating",flush=True)
rs=[]
for p in (1,-1,2,-2):
    Q,K,N=tilt(p)
    for nut in (s.Rational(1,2),s.Rational(1,3),0):
        val=vector(half,s.sympify(nut),s.Integer(1))
        M=(val(Q).T*val(W)).col_join(val(K).T*val(W)+val(N).T*val(W.diff(r))).applyfunc(simp)
        assert not any(u.has(s.Float) for u in M)
        rs.extend(M.tolist())
        A=A.col_join(M)
    assert check('inclination '+str(p),A,7)==0
print('extended kernel', [list(v) for v in A.nullspace()])
matrices['tilt']=[[str(z) for z in row] for row in rs]
# Quotient by a completely free scalar coefficient multiplying (delta S)^2,
# separately at each background point with an independent radial derivative.
# Keep the four linear-Ricci Hessian columns.
qrows=[]
testnuts=[s.Rational(i,5) for i in range(-4,5)]
slopes=[0,s.Rational(1,3),-s.Rational(1,3),s.Rational(2,3),-s.Rational(2,3)]
tilts=[tilt(p) for p in slopes]
for k in testnuts:
    val=vector(half,k,s.Integer(1))
    w=val(W);dw=val(W.diff(r))
    block=[]
    for Q,K,N in tilts:
        z4=val(Q).T;z3=val(K).T;zd=val(N).T
        a=z4*w;b=z3*w+zd*dw
        row4=[a[j] for j in [*range(7),15,16,17,18]]+[z4[4],0]
        row3=[b[j] for j in [*range(7),15,16,17,18]]+[z3[4],zd[4]]
        block.extend([row4,row3])
    Tm=s.Matrix(block).applyfunc(simp)
    assert not any(u.has(s.Float) for u in Tm)
    # annihilate both nuisance columns on the left
    for v in Tm[:,11:].T.nullspace():
        assert v.T*Tm[:,11:]==s.zeros(1,2)
        row=list(v.T*Tm[:,:11])
        if any(row):qrows.append(row)
Z=s.Matrix(qrows)
assert check('arbitrary algebraic quadratic S + four linear, inclinations',Z,7)==1
assert check('arbitrary algebraic quadratic S + four linear, inclinations + rotating',Z,7,True)==0
print('quotient nullspace', [list(v) for v in Z.nullspace()])
matrices['quotient']=[[str(z) for z in row] for row in qrows]
open('logs/matrices.json','w').write(json.dumps(matrices,indent=1)+'\n')
