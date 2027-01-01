"""Direct transverse trace on r=constant screen, exact quadratic extensions."""
if not __debug__:
    raise RuntimeError("Enable assertions (no -O, -OO or PYTHONOPTIMIZE)")
import sympy as s
r,y=s.symbols('r y',real=True)
def transverse(m,A,P,K,point):
    R=r*r-2*m*r+A; D=A-y*y; S=r*r+y*y
    U=s.sqrt(P*P-K*R); V=s.sqrt(K*D-P*P)
    T=s.Matrix([1,0,0,y*y]); Z=s.Matrix([1,0,0,-r*r])
    G=s.diag(0,S/R,S/D,0)-R/S*T*T.T+D/S*Z*Z.T
    screen=s.Matrix([[1,0],[0,0],[0,1],[0,V/(P*D)]])
    k=s.Matrix([P*(r*r/R+y*y/D),U,V,P*(1/R-1/D)])/S
    W=s.Matrix([0,-R/U,0,0]); nn=W+W.dot(G*W)*k/2
    at=lambda z:s.simplify(z.subs(point))
    for expr in [nn.dot(G*nn),nn.dot(G*k)+1,k.dot(G*k),*(screen.T*G*nn)]:
        assert at(expr)==0
    q=at(screen.T*G*screen)
    # Lie derivative computation, with n field chosen on the foliation of level sets.
    X=[s.Symbol('tau'),r,y,s.Symbol('psi')]
    def expansion(z):
        Lie=G.diff(r)*z[1]+G.diff(y)*z[2]+G*z.jacobian(X)+z.jacobian(X).T*G
        return s.simplify((q.inv()*at(screen.T*Lie*screen)).trace()/2)
    theta=expansion(k); tr=expansion(nn)
    assert s.simplify(theta-at((U.diff(r)+V.diff(y))/S))==0
    assert s.simplify(tr-expansion(W)-at(W.dot(G*W))*theta/2)==0
    print('M',m,'theta_k',theta,'theta_n',tr)
    return theta,tr
x=s.Rational(47,32); z=s.Rational(1,2)
h1,t1=transverse(1,s.Rational(13,16),s.Rational(1,4),1,{r:x,y:z})
h2,t2=transverse(2,s.Integer(4),s.Integer(4),16,{r:2*x,y:2*z})
assert s.simplify(h1-h2)==0
jump=s.simplify(t2-t1)
assert jump.is_zero is False
assert s.simplify(jump-45*s.sqrt(31)/248+3*s.sqrt(2)/16)==0
print('PASS affine outgoing expansion agrees, trace jump =',jump)
