"""Independent checks for the marked graph and the auxiliary controls."""
import sympy as sp

def run():
    def zero(expr):
        result=sp.factor(sp.cancel(expr))
        if result!=0: raise ValueError(result)
    r,b,z,m,q,G,beta,x=sp.symbols('r b z m q G beta x',positive=True)
    pi=sp.pi
    # In proper distance use lapse z(r) as a jet, with z dz/dr=f'/2.
    f=1-2*m/r+q**2/r**2
    def D(a):
        return sp.expand(z*sp.diff(a,r)+sp.diff(f,r)/2*sp.diff(a,z))
    def cut(a):
        return sp.cancel(a.subs({r:b,m:(b+2*q*q/b)/3}).subs(q**2,b**2*(1-3*z**2)))
    density=r*r*z
    alpha=z/b
    charge=q*q/r**4
    # Graph expansion by divergence, including derivatives of the inverse metric.
    j1=D(density)
    j2=D(j1)
    j3=D(j2)
    zero(cut(j1/density)-3*alpha)
    zero(cut(j2-density*charge)-2*alpha*cut(j1))
    zero(cut((j3-D(density*charge))/density)-2*alpha*cut(j2/density)
         -2*alpha*(1-6*z**2)/b**2)
    for inverse in (z**-2,r**-2):
        grad=(D(density*inverse)-density*D(inverse)/2)/(density*inverse)
        zero(cut(grad)-alpha-alpha)
    # Vary b along the solution curve, then independently with V fixed.
    d=sp.symbols('d',positive=True)
    I=beta/G*(m+b*b*sp.diff(f,r).subs(r,b)/2+2*b*f.subs(r,b)+q*q/b)
    Ip=I.subs(m,(b+2*q*q/b)/3)
    V=4*pi*beta*b*b*sp.sqrt((1-q*q/b**2)/3)
    zero(sp.diff(Ip,b)-sp.diff(V,b)*sp.sqrt((1-q*q/b**2)/3)/(2*pi*G*b))
    off=I.subs(m,(b+q*q/b-d*d/b**3)/2)
    for i,answer in [(1,0),(2,beta*(4-2*q*q/b**2)/(G*b))]:
        zero(sp.diff(off,b,i).subs(d**2,b**2*(b*b-q*q)/3)-answer)
    zero(Ip.subs({b:x,q:0,beta:4*pi})/(pi/G)-2-(16*x/3-2))
    # Sectional data on the six two-planes. Project out Ricci traces plane by plane.
    def tensors(curvature):
        ij=[(i,j) for i in range(4) for j in range(i+1,4)]
        ric=[sum(k for pair,k in zip(ij,curvature) if i in pair) for i in range(4)]
        scalar=sum(ric)
        weyl=4*sum((k-(ric[i]+ric[j])/2+scalar/6)**2 for (i,j),k in zip(ij,curvature))
        euler=8*sum(curvature[i]*curvature[5-i] for i in range(3))
        return ric,scalar,weyl,euler
    ric,R,W,E=tensors([-sp.diff(f,r,2)/2]+[-sp.diff(f,r)/(2*r)]*4+[(1-f)/r**2])
    zero(R)
    for a,c in zip(ric,[-1,-1,1,1]):zero(a-c*charge)
    zero(W-48*(m*r-q*q)**2/r**8)
    zero(sp.integrate(4*pi*beta*r*r*sp.expand(W),(r,b,sp.oo))
         -64*pi*beta*(m*m/b**3-3*m*q*q/(2*b**4)+3*q**4/(5*b**5)))
    t=b**4/r**6
    ric,R,W,E=tensors([-2*t]*3+[t]*3)
    for a in [ric[0]+6*t,*ric[1:],R+6*t,W,E+48*t*t]:zero(a)
    k=b*b/r**4
    ric,R,W,E=tensors([0,-k,-k,0,0,k])
    for a in [ric[0]+2*k,*ric[1:],R+2*k,W-16*k*k/3,E]:zero(a)
    zero(tensors([-1/b**2,0,0,0,0,1/b**2])[2])
    # Isotropic derivative jump has zero projection into Weyl.
    i,j,l=sp.symbols('i j l')
    zero(tensors([i,j,l,0,0,0])[2]-2*(i*i+j*j+l*l-(i+j+l)**2/3))
    # Independently integrate the two halves in areal radius,
    # t=b^2/r^2 for GS and t=b/r for the thermal solution.
    v=sp.Symbol('v',positive=True)
    half=sp.integrate(1/sp.sqrt(1-v*v),(v,0,1))
    zero(2*2*pi**2/(16*pi*G)*12*b**4*half/(2*b*b)-3*pi**2*b*b/(4*G))
    zero(2*4*pi*beta/(16*pi*G)*4*b*b*half/b-pi*beta*b/G)
    # Master equation and bolt data for U=(4r-3)Y
    u=sp.Function('u')(r)
    L=sp.Symbol('L')
    Y=u/(4*r-3)
    eq=sp.diff(r*(r-1)*sp.diff(Y,r),r)+(6/(4*r-3)**2-L*r**2)*Y
    cubic=r*(r-1)*(4*r-3)*sp.diff(u,r,2)+(3-2*r)*sp.diff(u,r)+(2-L*r*r*(4*r-3))*u
    zero((4*r-3)**2*eq-cubic)
    zero(cubic.subs({L:0,u:3-2*r}).doit())
    # The nonconstant scalar gap is tight only at L=8 and u=1.
    zero(7*L*(L-3-3*v)-L*(L-3+9*v)-6*L*((L-8)+5*(1-v)))
    # Full gain alone does not exclude formal dominance for all x.
    cost=16*x/3-2
    zero(cost.subs(x,sp.Rational(2,5))-sp.Rational(2,15))
    if not (sp.Rational(2,15)<sp.Rational(29,100) and (16*sp.sqrt(6)/9-4)>sp.Rational(1,3)):
        raise ValueError('margins')

if __name__=='__main__':run()

def budget_tests():
    x,B=sp.symbols('x B', positive=True)
    wc=100*(x-sp.Rational(2,5)-sp.Rational(2,75))**2
    total=16*x/3-2+wc
    for a,d in enumerate([sp.Rational(46,225),0,200]):
        if sp.simplify(sp.diff(total,x,a).subs(x,sp.Rational(2,5))-d)!=0: raise ValueError('slope example')
    if not sp.Rational(46,225)<sp.Rational(29,100):raise ValueError('gain')
    t,l=sp.symbols('t l', nonnegative=True)
    if sp.expand(t**2+(t**2+l*(l+1))-(2*t**2+l**2+l))!=0:raise ValueError('Ricci symbol')
