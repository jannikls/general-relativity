"""Static all-degree lift and Lie algebra, verified by differentiation."""
from reduce import *
x,X,m,l,th=S.symbols('x X m l theta')
D=x*x-1
rho=S.sqrt(D)
i0=S.I
f=S.Function('f')(x,th)
def E(k,u):
    if k==0: return -i0*S.diff(u,th)
    return S.exp(i0*k*th)*(rho*S.diff(u,x)+k*i0*x*S.diff(u,th)/rho)
def comm(k,j): return E(k,E(j,f))-E(j,E(k,f))
lap=S.diff(D*f.diff(x),x)+f.diff(th,2)/D
for t in [comm(0,1)-E(1,f),comm(0,-1)+E(-1,f),comm(1,-1)-2*E(0,f),
          E(1,E(-1,f))+E(0,E(0,f))-E(0,f)-lap]:
    assert S.simplify(t.expand())==0
print('all brackets and Casimir verified as differential operators')
def H(u,l): return (D*u.diff(x)).diff(x)-(m*m/D+l*(l+1))*u
for k in [-1,1]:
    def step(v): return k*D*v.diff(x)+(l+(k+1)*S.S.Half)*x*v
    assert rat(D*H(step(f),l+k)-step(D*H(f,l)))==0
print('degree intertwining both directions, symbolic l,m')
# Tensor lift in half-gap units, r=x+X. Use derivative rules only after forming the tensor.
y=S.Function('y')(c)
pt=S.Function('p0')
u=pt(r-X)
dd=(r-X)**2-1
q=u.diff(r)
U=L*u-2*(r-X)*q
J=1-c**2
T=-(X*(r-X)+1)/r
Z=X**2-1
data=[(-3*u,T*u,0,-dd*q/L),
      (0,Z*dd*q/r,0,-r*T*u-X*dd*q/L),
      (U,T*U,2*q,-(dd*U.diff(r)-4*q)/L)]
sub={b:X+1,s:X-1,h:0}
rules=[]
for e,t,B,C in [(u,r,dd,L),(y,c,J,-L)]:
    second=(C*e-B.diff(t)*e.diff(t))/B
    for j in (4,3,2):
        rules.append((e.diff(t,j),second.diff(t,j-2)))
def normal(e):
    v=e.subs(sub)
    for k,j in rules:
        v=v.xreplace({k:j})
    return rat(v)
def lift():
    a0,w,k,A=[S.Function(name)(r) for name in ['a0','w','k','A']]
    g1=g*S.diag(w+a0,w-a0,-2*w,2*k-2*w,2*k-2*w)*y
    e,z=linear(g1,[0,0,0,0,p*A*J*y.diff(c)])
    eq=[normal(t) for t in list(e)+list(z) if t!=0]
    for j,row in enumerate(data):
        subs=dict(zip([a0,w,k,A],row))
        for t in eq:
            w0=normal(t.subs(subs).doit())
            assert w0==0,(j,S.factor(w0))
        # At x=1 use p=1, p'=L/2.
        assert rat(normal(3*row[1]-row[0]).subs({q:L/2,u:1}).subs(r,X+1))==0
        print('weight',j,'symbolic L: full 5D tensor lift and conicity OK')
    mat=S.Matrix([[-3,0,1],[-X,Z,-X],[-1,X,-1]])
    assert S.expand(mat.det())==-4
    gap=(b-s)/2
    src=S.Matrix([[S.S.Half,S.Rational(3,2),0],[-1,1,0],[0,0,1/(3*gap)]])*mat.subs(X,(b+s)/(b-s))
    refs=S.Matrix([[9*b,9*b*s,3*(b+2*s)],[6*(2*s-b),6*s*b,6*b],[2,b+s,2]])
    for j in range(3): assert all(rat(t)==0 for t in src[:,j].cross(refs[:,j]))
    print('source determinant',S.factor(refs.det()),'all source directions OK')
if __name__=='__main__': lift()
