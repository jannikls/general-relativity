"""Trace the gauge-fixed local operators (2112.09444 §§5.1,B). No fit."""
from itertools import combinations, combinations_with_replacement, product
import sympy as s
from common import check,finish
I=range(4)
id4=s.eye(4)
# Bivectors paired by Hodge dual. W on Lambda^+ and Lambda^- is symmetric traceless.
def st(v):
    a,b,c,d,e=s.symbols(v+'0:5')
    return s.Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])
U,V=st('u'),st('v')
W=U.row_join(V).col_join(V.row_join(U))
P=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
def skew(v):
    mat=s.zeros(4)
    for (i,j),a in zip(P,v):
        mat[i,j],mat[j,i]=a,-a
    return mat
L,f,g=s.symbols('Lambda f g')
F=skew([f,0,0,g,0,0]) # orthogonal canonical form at a point
F2=s.trace(F.T*F)
ric=(L-F2/2)*id4+2*F*F.T
R=s.trace(ric)
ric2=s.trace(ric*ric).expand()
T={(i,j):skew(W[:,k]) for k,(i,j) in enumerate(P)}
def rm(i,j):
    if i==j: return s.zeros(4)
    sgn=T[i,j] if (i,j) in T else -T[j,i]
    return sgn+skew([(ric[i,i]/2+ric[j,j]/2-R/6)*(id4[i,k]*id4[j,l]-id4[j,k]*id4[i,l]) for k,l in P])
cur={(i,j):rm(i,j) for i in I for j in I}
riem=sum(s.trace(o.T*o) for o in cur.values()).expand()
for i,j in product(I,repeat=2):
    check('Ricci contraction',sum(cur[k,i][k,j] for k in I)-ric[i,j])
# All 16 independent components of derivatives satisfying closure and co-closure
a=s.symbols('d0:24')
D=[skew(a[6*i:6*i+6]) for i in I]
conds=[sum(D[i][i,j] for i in I) for j in I]+[D[i][j,k]+D[j][k,i]+D[k][i,j] for i,j,k in combinations(I,3)]
sol=s.solve(conds,a,dict=True)[0]
assert len(sol)==8
D=[d.subs(sol) for d in D]
# Symmetric fields in ten independent components. Trace reversal implements the DeWitt inverse.
H=list(combinations_with_replacement(I,2))
base=[id4[:,i]*id4[:,j].T+(id4[:,j]*id4[:,i].T if i!=j else s.zeros(4)) for i,j in H]
def vec(h):return s.Matrix([h[i,j] for i,j in H])
def reverse(h):return h-id4*s.trace(h)/2
def eh(h):
    return reverse(s.Matrix(4,4,lambda i,j:sum(2*cur[i,k][j,l]*h[k,l] for k,l in product(I,repeat=2)))
        -id4*s.trace(ric*h)+(L*id4-ric)*s.trace(h))
Ehh=s.Matrix.hstack(*map(lambda h:vec(eh(h)),base))
def mixed(fn,sign):
    # Similarity on the photon removes sqrt(2). Upper coefficient 1, lower +/- 1/2.
    mats=[s.Matrix(4,4,lambda i,j:fn(i,j,k)) for k in I]
    top=s.Matrix.hstack(*(vec(reverse(h)) for h in mats))
    bot=s.Matrix(4,10,lambda i,j:sign*s.trace(mats[i]*base[j])/2)
    return s.zeros(10).row_join(top).col_join(bot.row_join(s.zeros(4)))
E=s.diag(Ehh,(3*F2/2-L)*id4)+mixed(lambda i,j,k:D[i][k,j]+D[j][k,i],1)
def omega(i,A):
    return mixed(lambda j,k,l:id4[l,j]*A[i,k]+id4[l,k]*A[i,j]-id4[j,i]*A[l,k]
                 -id4[k,i]*A[l,j]-id4[j,k]*A[i,l],-1)
om=[omega(i,F) for i in I]
def tr2(t):return sum(t[i,j]*t[j,i] for i in range(t.rows) for j in range(t.rows))
O2=G2=0
for i,j in P:
    o=cur[i,j]
    gop=s.Matrix.hstack(*(vec(o*h-h*o) for h in base))
    G2+=2*tr2(gop)
    op=s.diag(gop,o)+om[i]*om[j]-om[j]*om[i]+omega(j,D[i])-omega(i,D[j])
    O2+=2*tr2(op)
def hk(n,tr,ee,oo):
    return s.expand((n*(5*R**2-2*ric2+2*riem)+60*R*tr+180*ee+30*oo)/360)
# Triangular ghost mixing drops out of traces. Both ghost and antighost count.
ghost=-2*hk(5,R,ric2,-riem)
bulk=hk(14,E.trace(),tr2(E),O2)
total=bulk+ghost
euler=riem-4*ric2+R**2
weyl=riem-2*ric2+R**2/3
check('unwanted variables',total-total.subs({v:0 for v in a}))
def decompose(poly):
    ae,c,b=s.symbols('ae c b')
    eq=s.Poly((poly+ae*euler-c*weyl-b*R**2).expand(),*sorted(riem.free_symbols,key=str)).coeffs()
    ans=s.solve(eq,[ae,c,b],dict=True)
    assert len(ans)==1 and len(ans[0])==3
    vals=[ans[0][i] for i in (ae,c,b)]
    check('reconstruct',poly+vals[0]*euler-vals[1]*weyl-vals[2]*R**2)
    return vals
em=decompose(total)
# Spin bundle, trace Omega^2 = -Riem^2/2 for Dirac, fermion sign and Weyl half
nu=decompose(-hk(4,-R,R**2/4,-riem/2)/2)
z={f:0,g:0}
gravity=(hk(10,Ehh.trace(),tr2(Ehh),G2)-2*hk(4,R,ric2,-riem)).subs(z)
A,B=s.symbols('A B')
vac=s.solve(s.Poly((180*gravity-A*riem.subs(z)-B*L**2).expand(),*sorted(riem.subs(z).free_symbols,key=str)).coeffs(),[A,B],dict=True)[0]
check('vacuum',180*gravity-vac[A]*riem.subs(z)-vac[B]*L**2)
check('pure topology',vac[A]/45-s.Rational(212,45))
check('pure shape',-vac[B]/120-s.Rational(87,5))
def field(row):
    a,c,b=row
    return list(map(str,[a,c,b,4*(c-a),4*(c-6*b)]))
mix=[u+3*v for u,v in zip(em,nu)]
check('coupled c',em[1]-s.Rational(137,60))
check('neutrinos c',mix[1]-s.Rational(283,120))
res=dict(columns='a_E c b1 C_top k',bulk=field(decompose(bulk)),ghost=field(decompose(ghost)),
    EM=field(em),one_Weyl=field(nu),three_plus_EM=field(mix),vacuum_180=[str(vac[A]),str(vac[B])],
    traces={'E':str(E.trace().expand()),'E2':str(tr2(E).expand()),'Omega2':str(O2.expand())})
print({k:v for k,v in res.items() if k!='traces'})
finish('operators',res)
