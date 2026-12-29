"""First variation in polar areal coordinates, zonal representative for every l.
The generated files are differential operators, before separation in log time.
Stress units absorb 8 pi G. No background substitutions in Bianchi checks.
"""
if not __debug__: raise RuntimeError("optimization forbidden")
import sympy as S
from functools import lru_cache
from pathlib import Path
t,r,z,phi,L=S.symbols('t r z phi L')
coords=t,r,z,phi
I=range(4)
g=1-z*z
Y=S.Function('Y')(z)
Z=g*Y.diff(z)
def funcs(names):return [S.Function(s)(t,r) for s in names.split()]
alpha,a,H,J,M,K,A,B,rho,dr,u,v,du,dv,w,beta=funcs('alpha a H J M K A B rho dr u v du dv w beta')
f,h=funcs('f h'),funcs('df dh')
k=S.symbols('k')
bg=S.diag(-alpha**2,a**2,r*r/g,r*r*g)
inv=bg.inv()
def red(e):
    e=e.doit()
    for j in range(4,1,-1):
        e=e.xreplace({Y.diff(z,j):S.diff((2*z*Y.diff(z)-L*Y)/g,z,j-2)})
    return S.cancel(e)
def check(e):
    e=red(e)
    if e!=0:raise ValueError(str(e)[:320])
def d(e,i):return S.diff(e,coords[i])
def conn(G,U,l,i,j):
    return sum(U[l,m]*(d(G[m,j],i)+d(G[m,i],j)-d(G[i,j],m))/2 for m in I)
@lru_cache(None)
def C(l,i,j):return S.cancel(conn(bg,inv,l,i,j))
@lru_cache(None)
def Riem(i,j,m,n):
    return d(C(i,n,j),m)-d(C(i,m,j),n)+sum(C(i,m,l)*C(l,n,j)-C(i,n,l)*C(l,m,j) for l in I)
Ric=S.Matrix(4,4,lambda i,j:S.cancel(sum(Riem(l,i,l,j) for l in I)))
R=(inv*Ric).trace()
Ein=inv*Ric-S.eye(4)*R/2
def separate(rows):
    # Evaluate at T=1 after applying all t,r derivatives at fixed physical
    # coordinates. Time differentiation increases the weight by one.
    x,s,omega=S.symbols('x s omega')
    weight={alpha:0,a:0,rho:2,u:0,v:0,dr:s+2,beta:s-1,w:s-1,A:s+1,B:s+1}
    for obj in [H,J,M,K,du,dv]:weight[obj]=s
    maps={}
    for obj,value in weight.items():
        maps[obj]=([obj],S.Matrix([[value]]),0)
    for pair,power in [(f,0),(h,s)]:
        for i,obj in enumerate(pair):
            maps[obj]=(pair,S.Matrix([[power,omega],[-omega,power]]),i)
    @lru_cache(None)
    def jet(obj,m,n):
        group,mat,i=maps[obj]
        y=S.Matrix([p.func(x).diff(x,n) for p in group])
        for k in range(m):y=(mat+(n+k)*S.eye(len(group)))*y+x*y.diff(x)
        return S.expand(y[i])
    sub={o:jet(o,0,0) for o in maps}
    sub[r]=x
    for _,q in rows:
        for der in q.atoms(S.Derivative):
            if der.expr in maps:
                sub[der]=jet(der.expr,der.variables.count(t),der.variables.count(r))
    out=[(name,q.xreplace(sub)) for name,q in rows]
    for name,q in out:
        assert not q.has(t,r)
    return out

def run(odd):
    tag='axial' if odd else 'polar'
    G=S.zeros(4)
    if odd:
        G[0,3]=G[3,0]=r*r*Z*A
        G[1,3]=G[3,1]=r*r*Z*B
    else:
        G=S.diag(H,M,K*r*r/g,K*r*r*g)*Y
        G[0,1]=G[1,0]=J*Y
    U=-inv*G*inv
    assert (bg*U+G*inv).applyfunc(red)==S.zeros(4)
    @lru_cache(None)
    def D(l,i,j):return red(conn(G,inv,l,i,j)+conn(bg,U,l,i,j))
    @lru_cache(None)
    def curvature(i,j,m,n):
        return d(D(i,n,j),m)-d(D(i,m,j),n)+sum(
            D(i,m,l)*C(l,n,j)+C(i,m,l)*D(l,n,j)-D(i,n,l)*C(l,m,j)-C(i,n,l)*D(l,m,j) for l in I)
    T=S.Matrix(4,4,lambda i,j:red(sum(curvature(l,i,l,j) for l in I)))
    assert T==T.T
    mixed=U*Ric+inv*T
    E=(mixed-S.eye(4)*mixed.trace()/2).applyfunc(red)
    def div(P,Q,j):
        return red(sum(d(Q[i,j],i)+sum(C(i,i,l)*Q[l,j]-C(l,i,j)*Q[i,l]+
                 D(i,i,l)*P[l,j]-D(l,i,j)*P[i,l] for l in I) for i in I))
    for j in I:check(div(Ein,E,j))
    print(tag,'four off-shell contracted Bianchi identities PASS',flush=True)
    if odd:
        F=r**4*(A.diff(r)-B.diff(t))/(alpha*a)
        boxU=S.diff(2*r*alpha/a,r)/(alpha*a)
        for i in range(2):
            check(2*T[i,3]-Z*((L-boxU)*[A,B][i]-[alpha/a,a/alpha][i]*d(F,1-i)/r**2))
        check(2*alpha*a*T[2,3]-g*Y.diff(z,2)*(d(r*r*B*alpha/a,1)-d(r*r*A*a/alpha,0)))
    # Extreme Weyl projections. For this metric jet h_mm=0, so trace subtractions drop.
    def lower(i,j,m,n):
        return sum(bg[i,l]*curvature(l,j,m,n)+G[i,l]*Riem(l,j,m,n) for l in I)
    psi=[]
    for sign in (-1,1):
        null=[1/alpha,sign/a]
        angular=[g,sign*S.I]
        q=red(sum(null[i]*null[j]*angular[m-2]*angular[n-2]*lower(i,m,j,n)
                  for i in range(2) for j in range(2) for m in (2,3) for n in (2,3))/(4*g*r*r))
        assert q!=0
        check(q.subs(Y,1).subs(L,0))
        check(q.subs(Y,z).subs(L,2))
        psi.append(q)
    # Two independent real fields, R_ij = 2 sum f_i f_j.
    variation=[S.Integer(0) if odd else a0*Y for a0 in h]
    scalar=T.copy()
    wave=[]
    for F0,F1 in zip(f,variation):
        scalar-=S.Matrix(4,4,lambda i,j:2*(d(F0,i)*d(F1,j)+d(F1,i)*d(F0,j)))
        def dd(p,i,j):return d(d(p,i),j)-sum(C(l,i,j)*d(p,l) for l in I)
        wave.append(red(sum(U[i,j]*dd(F0,i,j)+inv[i,j]*(dd(F1,i,j)-sum(
                    D(l,i,j)*d(F0,l) for l in I)) for i in I for j in I)))
    if odd:assert wave==[0,0]
    # Fluid covariant velocity. Keep delta normalization as one algebraic row.
    vel=S.Matrix([u,v,0,0])
    pert=S.Matrix([0,0,0,beta*Z]) if odd else S.Matrix([du*Y,dv*Y,w*Y.diff(z),0])
    den=0 if odd else dr*Y
    norm=red((vel.T*U*vel+2*vel.T*inv*pert)[0])
    S0=rho*((1+k)*inv*vel*vel.T+k*S.eye(4))
    S1=den*((1+k)*inv*vel*vel.T+k*S.eye(4))+(1+k)*rho*((U*vel+inv*pert)*vel.T+inv*vel*pert.T)
    euler=[div(S0,S1,j) for j in I]
    if odd:
        assert euler[:3]==[0]*3
        check(euler[3]-(1+k)*sum(d(alpha*a*r*r*rho*(inv*vel)[j]*beta,j) for j in (0,1))*Z/(alpha*a*r*r))
    rows=[]
    for label,mat in (('EKG',scalar),('EulerEinstein',E-S1)):
        for i in I:
            for j in I:
                q=red(mat[i,j])
                if q!=0:rows.append((label+str(i)+str(j),q))
    rows+=list(zip(['KG1','KG2','normalization','conservation_t','conservation_r','conservation_z','conservation_phi','Cminus','Cplus'],wave+[norm]+euler+psi))
    Path(tag+'.txt').write_text(''.join(f'{name} = {value}\n' for name,value in rows))
    css=separate(rows)
    Path(tag+'_css.txt').write_text(''.join(f'{name} = {value}\n' for name,value in css))
    print(tag,'generated' ,len(rows),'rows including extreme curvature',flush=True)
if __name__=='__main__':
    run(True)
    run(False)
