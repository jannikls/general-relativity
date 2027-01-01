"""Generic affine-shell stress, using first-kind Christoffels on the cut."""
if not __debug__: raise RuntimeError("Enable assertions")
import sympy as s
def check(label,z):
    if s.cancel(z)!=0: raise ValueError(label,s.factor(z))
    print('PASS',label)
r,y,M,A,K,P,c,U,V=s.symbols('r y M A K P c U V')
S=r*r+y*y;R=r*r-2*M*r+A;D=A-y*y
F=(D-R)/S
T=(0,1,2,3)
g=s.Matrix([[F,0,0,y*y*F-D],[0,S/R,0,0],[0,0,S/D,0],[y*y*F-D,0,0,y*y*(y*y*F-D)+D*r*r]])
co=[s.Symbol('tau'),r,y,s.Symbol('psi')]
k=s.Matrix([P*(r*r/R+y*y/D),U,V,P*(1/R-1/D)])/S
e=s.Matrix([[1,0],[0,0],[0,1],[0,V/(P*D)]])
C=s.Matrix(4,4,lambda i,j:sum(k[b]*(g[b,i].diff(co[j])+g[b,j].diff(co[i])-g[i,j].diff(co[b]))/2 for b in T))
# H_{ri} = -Gamma^a_{ri} p_a for i=tau,y,psi.
actual=-R/U*(C[1,:]*e)
om=-P*F.diff(r)/(2*U)
w=-y/S-r*V/(S*U)+y*y*V*om/(P*D)
check('omega_tau',actual[0]-om)
check('omega_y',actual[1]-w)
det=(e.T*g*e).det()
check('cut determinant',det.subs(V**2,K*D-P**2)-(P**2-K*R)/P**2)
# V independent of r. W theta from radial log derivative, then null correction.
tr=-R/(2*U)*det.diff(r).subs(V**2,K*D-P**2)*P**2/U**2+R/(2*U**2)*(-K*R.diff(r)/(2*U)-K*y/V)
check('transverse expansion',tr-K*R/(2*U**2)*((r-M)/U-y/V))
delta=(c**2-1)*P**2
def pull(z): return z.xreplace({M:c*M,A:c*c*(A+delta),r:c*r,y:c*y,K:c**4,P:c**4*P,U:c**3*U,V:c**3*V})
check('stationary current jump',pull(om)-om)
check('angular current jump',c*pull(w)+om*delta*y**2*V/(P*D*(D+delta))-w)
jump=(1-1/c**2)*((r-M)/U-y/V)/2
check('density jump',(pull(tr)-tr.subs(K,1)-jump).subs(U**2,P**2-R).subs(U**(-3),1/(U*(P**2-R))))
rate=U*jump.diff(r)+V*jump.diff(y)-(r-M)*jump.diff(U)-y*jump.diff(V)
check('conservation',rate+(-(r-M)/U-y/V)*jump)
