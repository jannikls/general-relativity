"""Referee calculation. No subject code. Coordinate jets at a rotated equator.
Construct R_abcd via lowered Christoffels and metric Hessians, both azimuthal
and polar jets. Only read the five reference expressions AFTER computing NP.
"""
import sympy as S
from itertools import product
from functools import cache
from pathlib import Path
if not __debug__:raise SystemExit('assertions required')
u,r,th,az=S.symbols('u r theta phi')
X=u,r,th,az
I=range(4)
ij=list(product(I,repeat=2))
ijkl=list(product(I,repeat=4))
L,e=S.symbols('L eps')
g,b,c,U,v,m,f,F=[S.Function(a)(u,r) for a in ('g','b','c','U','V','d','f','F')]
Y=S.Function('Y')(th,az)
sin=S.sin(th);cos=S.cos(th)
ds=S.diag(-b*g,0,r*r,r*r*sin**2)
ds[0,1]=ds[1,0]=-g
ds[0,0]*=1+e*(v+m)*Y
ds[0,1]=ds[1,0]=-g*(1+e*m*Y)
for A in (2,3): ds[A,0]=ds[0,A]=-e*r*r*U*Y.diff(X[A])
ds[2,2]+=e*r*r*c*(Y.diff(th,2)+L*Y/2)
ds[3,3]+=e*r*r*c*(Y.diff(az,2)+sin*cos*Y.diff(th)+L*sin**2*Y/2)
ds[2,3]=ds[3,2]=e*r*r*c*(Y.diff(th,az)-cos/sin*Y.diff(az))
phi=F+e*f*Y
# harmonic PDE in normal form Y_tt = -cot(t) Y_t - csc^2(t) Y_pp - L Y
jet={}
for a in range(5):
    for j in range(5-a):
        if a<2:t=S.Symbol('y%d%d'%(a,j))
        else:
            expr=(-cos/sin*Y.diff(th)-Y.diff(az,2)/sin**2-L*Y).diff(th,a-2,az,j)
            t=expr.xreplace(jet).subs(th,S.pi/2).expand()
        jet[Y.diff(th,a,az,j)]=t
y,yt,ya,yaa,yta=S.symbols('y00 y10 y01 y02 y11')
def point(x):return x.xreplace(jet).subs(th,S.pi/2)
def part(x,n):return S.cancel(x.diff(e).subs(e,0) if n else x.subs(e,0))
def dual(x):return part(x,0)+e*part(x,1)
def zero(x):
    x=S.cancel(x)
    assert x==0,x
metric=ds.applyfunc(point)
# use cofactors of full metric (differentiate at e=0)
inv=metric.adjugate()/metric.det()
inv=inv.applyfunc(dual)
for i,j in ij:zero(dual((metric*inv)[i,j])-int(i==j))
@cache
def grad(i,j,k):return point(ds[i,j].diff(X[k]))
@cache
def hess(i,j,k,l):return point(ds[i,j].diff(X[k],X[l]))
@cache
def lower(a,i,j):return (grad(a,i,j)+grad(a,j,i)-grad(i,j,a))/2
@cache
def gamma(a,i,j):return dual(sum(inv[a,h]*lower(h,i,j) for h in I))
@cache
def R(i,j,k,l):
    if i==j or k==l:return S.Integer(0)
    if i>j:return -R(j,i,k,l)
    if k>l:return -R(i,j,l,k)
    if (i,j)>(k,l):return R(k,l,i,j)
    curvature=(hess(i,l,j,k)+hess(j,k,i,l)-hess(j,l,i,k)-hess(i,k,j,l))/2
    return dual(curvature+sum(lower(h,j,k)*gamma(h,i,l)-lower(h,j,l)*gamma(h,i,k) for h in I))
ric=S.Matrix(4,4,lambda j,l:dual(sum(inv[i,k]*R(i,j,k,l) for i,k in ij)))
scal=dual(sum(inv[i,j]*ric[i,j] for i,j in ij))
eq=ric-S.Matrix(4,4,lambda i,j:2*point(phi.diff(X[i])*phi.diff(X[j])))
wave=dual(sum(inv[i,j]*(point(phi.diff(X[i],X[j]))-sum(gamma(h,i,j)*point(phi.diff(X[h])) for h in I)) for i,j in ij))
print('constructed all 16 Ricci, stress, Hessian wave')
def pair(A,i,j,k,l):
    return metric[i,k]*A[j,l]-metric[i,l]*A[j,k]+metric[j,l]*A[i,k]-metric[j,k]*A[i,l]
@cache
def wt(i,j,k,l):
    if i==j or k==l:return S.Integer(0)
    if i>j:return -wt(j,i,k,l)
    if k>l:return -wt(i,j,l,k)
    if (i,j)>(k,l):return wt(k,l,i,j)
    return dual(R(i,j,k,l)-pair(ric,i,j,k,l)/2+scal*pair(metric,i,j,k,l)/12)
weyl={a:wt(*a) for a in ijkl}
for j,l in ij:zero(dual(sum(inv[i,k]*weyl[i,j,k,l] for i,k in ij)))
C0={a:x.subs(e,0) for a,x in weyl.items()}
C1={a:x.diff(e) for a,x in weyl.items()}
for i,j,k,l in ijkl:zero(C1[i,j,k,l]+C1[i,k,l,j]+C1[i,l,j,k])
l=S.Matrix([0,1,0,0]);n=S.Matrix([1,-b/2,0,0])/g
M=S.Matrix([0,0,-1,S.I])/(r*S.sqrt(2));Mb=M.xreplace({S.I:-S.I})
frame=S.Matrix.hstack(l,n,M,Mb)
assert (frame.T*metric.subs(e,0)*frame).applyfunc(S.cancel)==S.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,1,0]])
def np(T,legs):
    return -sum(T[a]*S.prod(v[j] for v,j in zip(legs,a)) for a in ijkl if T[a]!=0)
def replace(legs,i,a):return legs[:i]+(a,)+legs[i+1:]
out=[]
for legs in [(l,M,l,M),(n,Mb,n,Mb)]:
    zero(np(C0,legs))
    # angular derivatives vanish at equator by isotropy (sphere metric jet zero).
    for coord in [u,r]:zero(np({a:x.diff(coord) for a,x in C0.items()},legs))
    for i,j in ij:zero(np(C0,replace(legs,i,S.eye(4)[:,j])))
    out.append(S.cancel(np(C1,legs)))
middle=(l,M,Mb,n)
coul=S.cancel(np(C0,middle))
dfra=-inv.subs(e,0)*metric.diff(e)/2
p2=S.cancel((np(C1,middle)+sum(np(C0,replace(middle,i,dfra*middle[i])) for i in I))/y)
comp=inv.subs(e,0)[:2,:2]*S.Matrix([-r*r*(U+c.diff(u)/2),-r*r*c.diff(r)/2])
comp2=p2-comp[0]*coul.diff(u)-comp[1]*coul.diff(r)
ext=[]
for x,sign in zip(out,[-1,1]):
    ang=-L*y-2*yaa+sign*2*S.I*yta
    a=S.cancel(x/ang)
    assert not a.free_symbols.intersection({y,yt,ya,yaa,yta})
    ext.append(a)
print('256 Weyl and variations, trace, Bianchi, gauge (32 slots, transport), nonzonal NP')
# archived data, no importing or executing code in subject. Restrict formula grammar.
import ast
def readexpr(text):
    loc={a:S.Function(a) for a in 'gbcdVUY'}
    loc.update(u=u,r=r,m=S.Symbol('m'),L=L,Subs=S.Subs,Derivative=S.Derivative)
    def walk(a):
        if isinstance(a,ast.Name):return loc[a.id]
        if isinstance(a,ast.Constant) and type(a.value)==int:return S.Integer(a.value)
        if isinstance(a,ast.Tuple):return tuple(map(walk,a.elts))
        if isinstance(a,ast.Call) and isinstance(a.func,ast.Name) and not a.keywords:return loc[a.func.id](*map(walk,a.args))
        if isinstance(a,ast.UnaryOp) and isinstance(a.op,ast.USub):return -walk(a.operand)
        if isinstance(a,ast.BinOp):
            import operator as op
            return {ast.Add:op.add,ast.Sub:op.sub,ast.Mult:op.mul,ast.Div:op.truediv,ast.Pow:op.pow}[type(a.op)](walk(a.left),walk(a.right))
        raise ValueError(a)
    return walk(ast.parse(text,mode='eval').body)
x=S.Symbol('m'); Z=S.Function('Y')(x).diff(x,2).subs(x,0)
for label,val,line in zip(['background Psi2','delta Psi0','delta Psi2 / Y','compensated delta Psi2 / Y','delta Psi4'],
    [coul,Z*ext[0],p2,comp2,Z*ext[1]],(Path(__file__).parent/'weyl_exact.txt').read_text().splitlines(),strict=True):
    zero(val-readexpr(line.removeprefix(label+' ')))
    print('exact',label)
# retain arbitrary local b,r, strip common separated factor only AFTER differentiation
z,h,k,G,s=S.symbols('z h k G lam')
C,T,T1,W,J,J1,V,V1,V2,M,M1,M2,A,Q,Q1,h1=S.symbols('c t Dt w j Dj v Dv DDv m Dm DDm f Df DDf Dh')
d=1-z; B=2-G; Z1=z*B; E=z*(1+s)-G; G1=G*(h*h-G+1)
beta=1-k*k; Den=beta-s; H=z*k+(z-G)*h
P=G*(L*(L-2)*C/4+(L/2+1)*M)-L*(J+4*W)/2
jet2={}
br=S.Symbol('b0')
def put(field,a,a1,a2,rate=s,rad=0):
    # r^rad field has dimension zero. D a1=a2, at fixed u.
    w=br*z/(2*r)
    jet2.update({field:a/r**rad,field.diff(r):(a1-rad*a)/r**(rad+1),
     field.diff(r,2):(a2-(2*rad+1)*a1+rad*(rad+1)*a)/r**(rad+2),
     field.diff(u):w*(rate*a+a1)/r**rad,
     field.diff(u,r):w*(rate*(a1-rad*a)+a2-rad*a1)/r**(rad+1),
     field.diff(u,2):w*w*(rate*(rate+1)*a+(2*rate+1)*a1+a2)/r**rad})
put(g,br*G,br*G*h*h,br*G*(h**4+2*h*h1),0)
put(b,br,br*(G-1),br*(G*h*h-G+1),0)
put(F,S.Symbol('F0'),h,h1,0)
jet2[F.diff(u)]=br*z*(k+h)/(2*r)
jet2[F.diff(u,2)]=(br*z/(2*r))**2*(k+h+h1)
for field,a,a1,a2 in [(c,C,T,T1),(m,M,M1,M2),(v,V,V1,V2),(f,A,Q,Q1)]:put(field,a,a1,a2)
# D(rU)=rU+b j, so Dw=(2-G)w+j
put(U,br*W,br*(W+J),br*(W+G*J+J1),rad=1)
def jetval(x):return S.cancel(x.xreplace(jet2))
def bgzero(x):
    zero(S.cancel(x.subs(h1,H/d)).subs(G,1+k*k-d*(k+h)**2))
for a in [*eq,wave]:bgzero(jetval(part(a,0)))
bgzero(r*r*jetval(coul)-(G-1)/(2*G)-(h*h-z*(k+h)*h)/(6*G))
eqs=eq.applyfunc(lambda x:jetval(part(x,1)))
wave1=jetval(part(wave,1))
print('all background equations and Coulomb')
resM=M1-2*h*Q
resJ=J1+(G+1-h*h)*J-G*((L/2-1)*T+M1-2*M+4*h*A)
resV=V1+G*V-P
resT=d*T1-E*T-z*s*C-2*J-4*W+2*G*M
resQ=d*Q1-E*Q-(z*s+L*G)*A+L*h*W+(V1+G*V)*h+V*h1
sup=(J1+(G+1-h*h)*J)/G+2*W+V1+(G-1+h*h)*V-z/2*((L/2-1)*(s*C+T)+(s*J+J1-(h*h-G+1)*J)/G+4*(k+h)*A+s*M+M1)
zero(r*r*eqs[1,1]-2*y*resM)
for i,ang in [(2,yt),(3,ya)]:
    for a,b1 in [(i,1),(1,i)]:zero(2*r*G*eqs[a,b1]-ang*resJ)
    for a,b1 in [(i,0),(0,i)]:zero(2*r*eqs[a,b1]/br-ang*sup)
for i,j in product((2,3),repeat=2):
    tf= yta if i!=j else (-L*y/2-yaa)*(1 if i==2 else -1)
    zero(G*eqs[i,j]+int(i==j)*resV*y+resT*tf/2)
zero(G*r*r*wave1-y*(resQ-M*(d*h1-H)))
def solve(expr,var):return S.cancel(var-expr/expr.diff(var))
rules={M1:solve(resM,M1),V1:solve(resV,V1),J1:solve(resJ,J1),T1:solve(resT,T1),Q1:solve(resQ,Q1)}
def impose(a):
    for obj in [V2,M2,J1,T1,M1,Q1,V1]:a=S.cancel(a.subs(obj,rules[obj]))
    return a
D1=lambda x:sum(x.diff(a)*b1 for a,b1 in [(z,Z1),(h,h1),(G,G1),(W,B*W+J),(J,J1),(V,V1),(C,T),(M,M1),(Q,Q1)])
rules.update({V2:D1(rules[V1]),M2:D1(rules[M1])})
for i,j in [(0,1),(1,0)]:bgzero(impose(eqs[i,j]))
mass=S.cancel(2*r*r*(eqs[0,0]/br**2-eqs[0,1]/br)/y)
assert not mass.has(y,yt,ya,yaa,yta)
print('2r^2(uu/b^2-ur/b)/Y =',S.factor(mass))
print('all 16 components accounted for, wave and radial residuals exact')
# flat limit of both supplementary equations, taken before horizon evaluation
eps=S.Symbol('scale')
for expr,target in [(sup,J-M+2*W+P-V-2*A),(mass,P-V-L*(W+V))]:
    flat=impose(expr).subs({G:1,s:0}).subs({h:eps*h,h1:eps*h1,k:eps},simultaneous=True)
    flat=flat.xreplace({a:eps*a for a in [C,T,W,J,V,M]})
    flat=S.cancel(flat/eps).subs(eps,0)
    print('flat source',S.factor(flat))
    zero(flat.subs(z,1)-target.subs(G,1))
# moving displacement obtained independently from the null graph
# r=R(u)(1+eps a e^(s tau)Y), R'=-b/2, R/(-u)=b/2 at horizon
a,p=S.symbols('a p')
speed=(-1+s)*a+(G-1)*a+V
zero(speed.subs(G,1+k*k).subs(a,V/Den))
# original Df equation plus derivative of the moving piece
pprime=rules[Q1]+(V1*h1+V*(D1(H)+Z1*h1)/d)/Den
N=(z*s+G*L)*A-L*h*W-P*h+(V*((z*(k+h)**2-Den)*H+Z1*(k+h)-G1*h)+(P-G*V)*H)/Den
bgzero((d*pprime-E*p-N).subs({Q:p-V*h1/Den,V1:P-G*V}))
zero(d*(p-V*h1/Den).subs(h1,H/d)-(d*p-V*H/Den))
# NP: s_time^2 b^2=(2r/z)^2
K=G+d*h*h+z*s
zero(4*r*r*jetval(ext[0])-T1-(1-h*h)*T)
zero((16*G**2*r*r*jetval(ext[1])).subs(T1,rules[T1])-
     (d*(1-K)*T-2*d*(J+G*M)-4*G*V+(K-2)*(4*W+z*s*C)))
print('PASS flat constraints, null displacement, shifted flow and both radial NP coefficients')
# General polar Lie variation, including angular shift. No gauge fixing in this check.
au,ar,at=[S.Function(name)(u,r) for name in ('au','ar','at')]
gen=[au*Y,ar*Y,at*Y.diff(th),at*Y.diff(az)/sin**2]
gbase=ds.subs(e,0)
def lie(i,j):
    return point(sum(gen[h]*gbase[i,j].diff(X[h])+gbase[h,j]*gen[h].diff(X[i])+gbase[i,h]*gen[h].diff(X[j]) for h in I))
def adv(x):return au*x.diff(u)+ar*x.diff(r)
dm=adv(g)/g+au.diff(u)+ar.diff(r)+b*au.diff(r)
dv=adv(b)/b+au.diff(u)-ar.diff(r)+2*ar.diff(u)/b-b*au.diff(r)
zero(lie(1,1)+2*g*au.diff(r)*y)
zero(lie(0,1)+g*dm*y)
zero(lie(0,0)+g*b*(dm+dv)*y)
for i,ang in [(2,yt),(3,ya)]:
    zero(lie(1,i)-(r*r*at.diff(r)-g*au)*ang)
    zero(lie(0,i)-(r*r*at.diff(u)-g*(b*au+ar))*ang)
zero(lie(2,2)+lie(3,3)-2*r*r*(2*ar/r-L*at)*y)
zero(lie(2,3)-2*r*r*at*yta)
zero(lie(2,2)-lie(3,3)-2*r*r*at*(-L*y-2*yaa))
zero(point(sum(gen[i]*F.diff(X[i]) for i in I))-adv(F)*y)
print('general polar Lie correction PASS')
# Direct constraint propagation on solutions of the radial equations.
# S = 2 r E_uA / b, N = 2r^2 E_uu / b^2 after E_ur vanishes (angular factors removed).
Srow=impose(sup)
Nrow=impose(mass)
def along(expr):
    ans=D1(expr)+expr.diff(T)*T1+expr.diff(A)*Q+expr.diff(h1)*(D1(H)+Z1*h1)/d
    return impose(ans)
bgzero(along(Srow)+G*Srow)
bgzero(along(Nrow)+2*(G-1)*Nrow+G*L*Srow)
print('direct propagation of both supplementary equations PASS')
# Any warped 2+2 spherical metric: parity and rotations force these covariant
# curvature blocks. Free functions include arbitrary sphere radius and orbit
# curvature. Single replacements also prove frame independence for this class.
radius=S.Function('radius')(u,r)
orb=S.Matrix([[-g*b,-g],[-g,0]])
Rbase,Rang,Q00,Q01,Q11=[S.Function(name)(u,r) for name in ('Rb','Ra','Q00','Q01','Q11')]
mixed=S.Matrix([[Q00,Q01],[Q01,Q11]])
def block(i,j,k,l1):
    if i==j or k==l1:return S.Integer(0)
    if i>j:return -block(j,i,k,l1)
    if k>l1:return -block(i,j,l1,k)
    if j<2 and l1<2:return Rbase*(orb[i,k]*orb[j,l1]-orb[i,l1]*orb[j,k])
    if i>=2 and k>=2:return Rang
    if i<2<=j and k<2<=l1 and j==l1:return mixed[i,k]
    return S.Integer(0)
# Remove the traces: a general Riemann tensor need not have vanishing
# single replacements (the rr matter flux would survive).
wm=S.diag(orb,radius**2,radius**2)
wi=wm.inv()
wr=S.Matrix(4,4,lambda j,l1:S.cancel(sum(wi[i,k]*block(i,j,k,l1) for i,k in ij)))
ws=S.cancel(sum(wi[i,j]*wr[i,j] for i,j in ij))
schouten=wr/2-ws*wm/12
def stripped(i,j,k,l1):
    return S.cancel(block(i,j,k,l1)-wm[i,k]*schouten[j,l1]+wm[i,l1]*schouten[j,k]
                    +wm[j,k]*schouten[i,l1]-wm[j,l1]*schouten[i,k])
warped={a:stripped(*a) for a in ijkl}
for j,l1 in ij:zero(sum(wi[i,k]*warped[i,j,k,l1] for i,k in ij))
for legs in [(l,frame[:,2]*r/radius,l,frame[:,2]*r/radius),(n,Mb*r/radius,n,Mb*r/radius)]:
    zero(np(warped,legs))
    for coord in [u,r]:zero(np({a:x.diff(coord) for a,x in warped.items()},legs))
    for i,j in ij:zero(np(warped,replace(legs,i,S.eye(4)[:,j])))
print('arbitrary warped radius including stationary points PASS')
