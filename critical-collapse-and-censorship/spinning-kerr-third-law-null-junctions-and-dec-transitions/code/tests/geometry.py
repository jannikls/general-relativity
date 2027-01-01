"""Independent calculation. At exact points use the all-lowered Riemann tensor
from the metric two-jet, and the Hessian of the shell defining function."""
if not __debug__: raise RuntimeError("Enable assertions")
import sympy as s
from itertools import product
from functools import lru_cache
M=s.Matrix
Q=s.Rational
def equal(label,a,b):
    if isinstance(a,s.MatrixBase): ok=all(s.simplify(z)==0 for z in a-b)
    else: ok=s.simplify(a-b)==0
    if not ok: raise ArithmeticError((label,s.simplify(a-b)))
def jet(g,X,sub):
    dim=len(X)
    I=range(dim)
    G=g.subs(sub)
    iv=G.inv()
    d=[g.diff(x).subs(sub) for x in X]
    dd=[[g.diff(x,y).subs(sub) for y in X] for x in X]
    # Christoffels with lowered first index
    L={(i,j):M([(d[i][a,j]+d[j][a,i]-d[a][i,j])/2 for a in I]) for i,j in product(I,repeat=2)}
    C={ij:iv*v for ij,v in L.items()}
    @lru_cache(None)
    def ri(i,j,k,l):
        return ((dd[j][k][i,l]+dd[i][l][j,k]-dd[j][l][i,k]-dd[i][k][j,l])/2
                +L[i,l].dot(C[j,k])-L[i,k].dot(C[j,l]))
    ric=M(dim,dim,lambda j,l:sum(iv[i,k]*ri(i,j,k,l) for i,k in product(I,repeat=2)))
    return G,iv,C,ri,ric
def shell(c):
    X=s.symbols('tau r y psi')
    tau,r,y,psi=X
    m,A,P,K=c,Q(13,16) if c==1 else 4,Q(c**4,4),c**4
    x0,y0=Q(47*c,32),Q(c,2)
    sub={r:x0,y:y0}
    val=lambda f:s.simplify(f.subs(sub))
    S=r**2+y**2
    R=r*r-2*m*r+A
    D=A-y*y
    U=s.sqrt(P*P-K*R)
    V=s.sqrt(K*D-P*P)
    # Expanded components, including determinant of the Killing block.
    g=M([[(2*m*r-S)/S,0,0,-A+2*m*r*y*y/S],
         [0,S/R,0,0],[0,0,S/D,0],
         [-A+2*m*r*y*y/S,0,0,(D*r**4-R*y**4)/S]])
    G,iv,C,ri,Ric=jet(g,X,sub)
    equal('vacuum',Ric,s.zeros(4))
    p=M([0,U/R,V/D,-P])
    k=iv*val(p)
    equal('null',val(p).dot(k),0)
    # k^perp screen via the graph. Use common coordinates tau_1,r_1,y_1.
    J=M([[1,0,0],[0,c,0],[0,0,c],[0,c*U/(P*R),c*V/(P*D)]])
    if c==2:
        r1,y1=r/c,y/c
        f=r1*r1-2*r1+Q(13,16)
        d=Q(13,16)-y1*y1
        e=Q(3,16)
        J[0,1]=-Q(3,4)*r1**2*s.sqrt(Q(1,16)-f)/(f*(f+e))
        J[0,2]=Q(3,4)*y1**2*s.sqrt(d-Q(1,16))/(d*(d+e))
    pull=s.simplify(val(J).T*G*val(J))
    e=val(J)[:,[0,2]]
    q=e.T*G*e
    # null rigging from the linear equations followed by projection along k
    b=(M.hstack(k,e,M([0,1,0,0])).T*G).inv()*M([-1,0,0,0])
    n=s.simplify(b+b.dot(G*b)*k/2)
    equal('rigging',M.hstack(k,e,n).T*G*n,M([-1,0,0,0]))
    H=val(p.jacobian(X))-M(4,4,lambda i,j:val(p).dot(C[i,j]))
    equal('affine',H*k,s.zeros(4,1))
    om=s.simplify(-e.T*H*n)
    def extr(a,b):
        sec=c*val(J[:,2].diff(y)) if a==b==1 else s.zeros(4,1)
        return -n.dot(G*(sec+sum((e[i,a]*e[j,b]*C[i,j] for i,j in product(range(4),repeat=2)),s.zeros(4,1))))
    tr=s.simplify((q.inv()*M(2,2,extr)).trace())
    # CKY screen at the same point. Use curvature directly in coordinate basis.
    T=M([1,0,0,y*y]);Z=M([1,0,0,-r*r])
    dr,dy=s.eye(4)[:,1],s.eye(4)[:,2]
    h=T*dr.T-dr*T.T
    w=dy*Z.T-Z*dy.T
    v1=-iv*val(r*h+y*w)*k
    v2=-iv*val(y*h-r*w)*k
    E=M.hstack(v1,v2)
    equal('screen',E.T*G*E,K*s.eye(2))
    def tidal(v):
        return s.simplify(sum(ri(i,j,l,a)*k[i]*v1[j]*k[l]*v[a] for i,j,l,a in product(range(4),repeat=4))/K)
    phase=tidal(v1)+s.I*tidal(v2)
    equal('phase',phase,-3*m*K/(x0-s.I*y0)**5)
    print('M',m,'Ricci, phase, affine, screen PASS','theta_n',tr,'omega',om.T)
    return pull,s.simplify(val(J)[:3,:].inv()*k[:3,:]),tr,om,s.simplify(q.inv())
p1,k1,t1,o1,i1=shell(1)
p2,k2,t2,o2,i2=shell(2)
equal('pullback',p1,p2)
equal('k push',k1,k2)
equal('kernel',p1*k1,s.zeros(3,1))
r,y=Q(47,32),Q(1,2)
F=Q(543,2465)
U,V=s.sqrt(31)/32,s.sqrt(2)/2
H=(y*y-Q(9,16)/F)*M([0,4*U/Q(33,1024),4*V/Q(9,16)])+M([1,0,0])
B=M([0,V,-U])
equal('squares',p1,F*H*H.T+16*B*B.T/F)
equal('jump',t2-t1,45*s.sqrt(31)/248-3*s.sqrt(2)/16)
print('pullback, kernel, trace PASS. 8pi mu =',s.simplify(t1-t2))
print('8pi j_A =',s.simplify(o2-o1).T,'8pi j^A =',s.simplify(i1*(o2-o1)).T,'pressure=0')
print('q_cut =',s.simplify(i1.inv()))
# Non-diagonal, angularly varying screen metric. All jets are rational.
z,l,x,y=s.symbols('z l x y')
a,b,c,d,e,f=s.symbols('a b c d e f')
X=[z,l,x,y]
Y=[x,y]
origin={i:0 for i in X}
at=lambda t:s.simplify(t.subs(origin))
q=M([[3+l+2*x+y**2+l*x+l**2,1+x*y+2*l-y],[1+x*y+2*l-y,2+l**2+3*x-y+l*y]])
om=M([2+x-l+2*y,3-2*x+2*l])
C=M([[1+l+x,2+l],[2+l,1-l+y]])
g=s.zeros(4)
g[0,1]=g[1,0]=-1
g[1,1]=a*z**2/2
g[2:,1]=2*z*om+z**2*M([b,c])/2
g[1,2:]=g[2:,1].T
g[2:,2:]=q+2*z*C+z**2*M([[d,e],[e,f]])/2
G,iv,_,_,Ric=jet(g,X,origin)
Ein=Ric-G*(iv*Ric).trace()/2
_,v,conn,_,rc=jet(q,Y,origin)
chi=q.diff(l)/2
theta=(q.inv()*chi).trace()
tn=(q.inv()*C).trace()
I=range(2)
# div chi as derivative of a mixed tensor
B=q.inv()*chi
def mixdiv(i):
    return sum(at(B[j,i].diff(Y[j]))+sum(conn[j,h][j]*at(B[h,i])-conn[j,i][h]*at(B[j,h]) for h in I) for j in I)
divom=sum(v[i,j]*(at(om[j].diff(Y[i]))-conn[i,j].dot(at(om))) for i,j in product(I,repeat=2))
equal('kk',Ein[1,1],-at(theta.diff(l))-(at(B)**2).trace())
for i in I:
    equal('kA',Ein[1,i+2],at(om[i].diff(l)+theta*om[i]-theta.diff(Y[i]))+mixdiv(i))
equal('kn',Ein[0,1],at(tn.diff(l)+theta*tn)+(v*rc).trace()/2-divom-at(om).dot(v*at(om)))
free=Ein-Ein.subs({w:0 for w in [a,b,c,d,e,f]})
expect=s.zeros(4)
expect[0,0]=-(v*M([[d,e],[e,f]])).trace()/2
expect[0,2]=expect[2,0]=-b/2
expect[0,3]=expect[3,0]=-c/2
expect[2:,2:]=-a*at(q)/2
equal('second derivatives',free,expect)
print('general jet Gkk Gkx Gky Gkn',Ein[1,1],Ein[1,2],Ein[1,3],Ein[0,1],'all free terms PASS')
# Variation of transverse transport, independent of z^2 tests
delta=M([[a,b],[b,c]])
g[2:,2:]+=2*z*l*delta
ric2=jet(g,X,origin)[-1]
variation=ric2-Ric
equal('transport',variation[2:,2:],2*delta)
print('Ric_AB C transport principal part PASS')
