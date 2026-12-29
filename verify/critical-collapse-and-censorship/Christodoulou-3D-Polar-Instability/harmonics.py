"""Linearize the Ricci tensor and scalar divergence in outgoing area gauge.
Axisymmetric representative, dummy angular coordinate m = cos(theta).
"""
import sympy as s
u,r,m,p=s.symbols('u r m p')
X=u,r,m,p
L=s.Symbol('L')
g,b,F,d,v,U,c,f=[s.Function(i)(u,r) for i in 'gbFdvUcf']
Y=s.Function('Y')(m)
S=1-m*m
def red(a,point=False):
    a=s.cancel(a)
    for n in range(5,1,-1):
        a=a.subs(Y.diff(m,n),s.diff((2*m*Y.diff(m)-L*Y)/S,m,n-2))
    if point:a=a.subs(m,0).doit()
    return s.cancel(a)
def lin(odd,flat=False):
    M=s.diag(-g*b,0,r*r/S,r*r*S)
    M[1,0]=M[0,1]=-g
    H=s.zeros(4)
    if odd:
        H[0,3]=H[3,0]=-r*r*U*S*Y.diff(m)
        H[2,3]=H[3,2]=r*r*c*S*Y.diff(m,2)/2
    else:
        H[0,0]=-g*(v+b*d)*Y
        H[0,1]=H[1,0]=-g*d*Y
        H[0,2]=H[2,0]=-r*r*U*Y.diff(m)
        H[2,2]=r*r*c*Y.diff(m,2)/2
        H[3,3]=-S*S*H[2,2]
    N=M.inv()
    B=-N*H*N
    I=range(4)
    def gam(A,T,k,i,j):
        return sum(A[k,l]*(T[l,i].diff(X[j])+T[l,j].diff(X[i])-T[i,j].diff(X[l]))/2 for l in I if A[k,l]!=0)
    G={(k,i,j):s.cancel(gam(N,M,k,i,j)) for k in I for i in I for j in I}
    D={(k,i,j):s.cancel(gam(B,M,k,i,j)+gam(N,H,k,i,j)) for k in I for i in I for j in I}
    def eq(i,j):
        Z=sum(D[k,i,j].diff(X[k])-D[k,i,k].diff(X[j])+
        sum(D[k,k,l]*G[l,i,j]+G[k,k,l]*D[l,i,j]-D[k,j,l]*G[l,i,k]-G[k,j,l]*D[l,i,k] for l in I) for k in I)
        if not odd: Z-=2*(F.diff(X[i])*(f*Y).diff(X[j])+F.diff(X[j])*(f*Y).diff(X[i]))
        return red(Z)
    if flat:
        return s.cancel(((eq(0,0)-eq(0,1))/Y).subs({g:1,b:1}).doit())
    # Use arbitrary Y and Y' at ordinary point, not equatorial parity.
    V=S*Y.diff(m) if odd else Y.diff(m)
    T=S*Y.diff(m,2) if odd else Y.diff(m,2)
    a=3 if odd else 2
    out={'rA':red(eq(1,a)/V),'uA':red(eq(0,a)/V)}
    if odd: out['tf']=red(2*eq(2,3)/T)
    else:
        Z,W=eq(2,2),eq(3,3)
        out.update(rr=red(eq(1,1)/Y),tf=red((Z-W/S**2)/T),tr=red((S*Z+W/S)/Y))
        out['wave']=red(sum((g*r*r*((B[i,j]+d*Y*N[i,j])*F.diff(X[j])+N[i,j]*(f*Y).diff(X[j]))).diff(X[i]) for i in I for j in I)/Y)
    return out
if __name__=='__main__':
    for odd in (False,True):
        for key,val in lin(odd).items(): print(key,val)

def verify():
    # Project on a jet at one scale, retaining the background equations.
    k,z,h,H,G,l=s.symbols('k z h H G lambda')
    C,T,TT,W,J,DJ,V,P,M,DM,A,Q,QQ=s.symbols('C T TT w j Dj v P m Dm f p pp')
    # b=1 at the evaluation point, r=1, -u=2/z
    jet={r:1,g:G,b:1,g.diff(r):G*h**2,b.diff(r):G-1,g.diff(u):G*z*h**2/2,
         F.diff(r):h,F.diff(r,2):H-h,F.diff(u):z*(k+h)/2,
         U:W,U.diff(r):J,U.diff(r,2):DJ+(G-3)*J,
         U.diff(r,u):z*(DJ+(G-1+l)*J)/2,
         d:M,d.diff(r):DM,d.diff(u):z*(l*M+DM)/2,v:V,v.diff(r):P-V}
    for a,i,j,t in ((c,C,T,TT),(f,A,Q,QQ)):
        jet.update({a:i,a.diff(r):j,a.diff(r,2):t-j,a.diff(u):z*(l*i+j)/2,a.diff(u,r):z*(l*j+t)/2})
    # Metric divided by k, background scalar divided by k, q=0.
    # No second derivatives survive in uu-ur.
    flatjet={**jet,v.diff(u):z*(P-V)/2,U.diff(u):z*(W+J)/2,f.diff(r):Q,f.diff(u):z*Q/2,
             F.diff(u):z*(1+h)/2}
    mass=lin(False,True).xreplace(flatjet).subs({G:1,l:0,DM:2*h*Q})
    assert s.cancel(2*mass.subs(z,1)-P+V+L*(W+V))==0
    for odd in [False,True]:
        e={key:expr.xreplace(jet) for key,expr in lin(odd).items()}
        m,dm,a=(0,0,0) if odd else (M,DM,A)
        ca=(L-2)*T/2+dm-2*m+4*h*a
        shift=DJ+(G+1-h*h)*J
        assert s.cancel(2*e['rA']-shift/G+ca)==0
        assert s.cancel(2*G*e['tf']+(1-z)*TT+(G-z*(l+1))*T-z*l*C-2*J-4*W+2*G*m)==0
        sup=shift/G+2*W-z/2*((L-2)*(l*C+T)/2+(l*J+DJ-(h*h-G+1)*J)/G+4*(k+h)*a+l*m+dm)
        sup+= -L*W if odd else P+(h*h-1)*V
        assert s.cancel(2*e['uA']-sup)==0
        if not odd:
            # h^2 belongs to metric background, remove it before scaling.
            raw=2*e['uA']
            flat=(raw.subs({h:s.Symbol('eps')*h,k:s.Symbol('eps'),A:A/s.Symbol('eps')})
                     .expand().subs(s.Symbol('eps'),0))
            assert s.cancel(flat.subs(DJ,ca-2*J).subs({G:1,l:0,z:1})-(J-M+2*W+P-V-2*A))==0
            assert s.cancel(e['rr']-2*DM+4*h*Q)==0
            assert s.cancel(G*e['tr']+2*P-2*G*(L*(L-2)*C/4+(L/2+1)*M)+L*(J+4*W))==0
            assert s.cancel(e['wave']-(1-z)*QQ-(G-z*(1+l))*Q+(z*l+L*G)*A-L*h*W-V*H-P*h)==0
    # Eliminate c,U from the two axial constraints, R=j/G in physical coordinates.
    R=s.Function('R')(u,r)
    psi=r*R
    pot=((L-3)*g+3*b)/r**2
    raw=(b*(R.diff(r)+2*R/r)-R.diff(u)).diff(r)-(L-2)*g*R/r**2-(R.diff(r)+2*R/r).diff(u)
    assert s.cancel((raw*r-(b*psi.diff(r)).diff(r)+2*psi.diff(u,r)+pot*psi).subs(g,b+r*b.diff(r)))==0
    n=s.Symbol('n')
    assert s.factor(s.Matrix([[n*(n+1),-4,-2],[0,n-1,-1],[-(L-2)*n/2,0,n+2]]).det()-n*(n+1)*(n*(n+1)-L))==0
    # Shift derivative p from Q to Q+v*Dh/(beta-lambda).
    beta=1-k*k
    Z=z*(2-G)
    DG=G*(h*h-G+1)
    D2h=((Z+z-G)*H+Z*(k+h)-DG*h)/(1-z)
    coeff=z*(l+1)-G
    correction=(1-z)*(V*D2h+(P-G*V)*H)-coeff*V*H-(beta-l)*V*H
    predicted=V*((z*(k+h)**2-beta+l)*(1-z)*H+Z*(k+h)-DG*h)+(P-G*V)*(1-z)*H
    assert s.cancel((correction-predicted).subs(G,1+k*k-(1-z)*(k+h)**2))==0
    print('Ricci rr, rA, uA, AB trace and shear, scalar divergence, odd master and moving-cone shift PASS')
