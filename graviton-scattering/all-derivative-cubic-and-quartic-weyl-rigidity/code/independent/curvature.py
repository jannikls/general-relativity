if not __debug__: raise SystemExit(90)
"""Full ordered-pair tensors from linear Christoffel symbols. No certificate imports."""
import itertools as it
import sympy as s
D=range(4)
pairs=list(it.product(D,repeat=2))
def units(i,j):
    b=s.zeros(4)
    b[i,j]=b[j,i]=1
    return b
def sym(b): return b.applyfunc(s.cancel)
def equal(a,b):
    if isinstance(a,s.MatrixBase): a=a-b; b=s.zeros(*a.shape)
    if (sym(a) if isinstance(a,s.MatrixBase) else s.cancel(a-b))!= (b if isinstance(a,s.MatrixBase) else 0):
        raise ArithmeticError((a,b))
def metric(m):
    global g,u,H
    g=m; u=m.inv(); H=s.kronecker_product(u,u)
def curvature(q,h):
    # first index of Gamma lowered, R_abcd = d_c Gamma_adb - d_d Gamma_acb
    G={(a,b,c):(q[b]*h[a,c]+q[c]*h[a,b]-q[a]*h[b,c])/s.Integer(2)
       for a,b,c in it.product(D,repeat=3)}
    R=s.Matrix([[q[c]*G[a,d,b]-q[d]*G[a,c,b] for c,d in pairs] for a,b in pairs])
    ric=sym(s.Matrix(4,4,lambda i,j:sum(u[a,c]*R[4*a+i,4*c+j] for a,c in pairs)))
    r=s.cancel((u*ric).trace())
    P=(ric-g*r/6)/2
    W=sym(R-s.Matrix([[g[a,c]*P[b,d]+g[b,d]*P[a,c]-g[a,d]*P[b,c]-g[b,c]*P[a,d]
                        for c,d in pairs] for a,b in pairs]))
    return W*H,u*(ric-g*r/4)*u,r,u*(ric-g*r/2)*u
def trace(A,B): return sum(A[j,i]*v for (i,j),v in B.todok().items())
metric(s.diag(-1,1,1,1))
basis=[]
for i in range(1,4):
    j,k=sorted({1,2,3}-{i})
    for sign in (-1,1):
        q=[1,0,0,0]; q[i]=sign
        for pol in (units(j,k),units(j,j)-units(k,k)):
            T,_,_,G=curvature(q,pol)
            equal(G,s.zeros(4))
            if s.Matrix([list(v) for v in basis+[T]]).rank()>len(basis): basis.append(T)
if len(basis)!=10: raise ArithmeticError("span")
x=s.symbols('w:10')
C=sum((a*b for a,b in zip(x,basis)),s.zeros(16))
L=C*H
# On covariant rank-four tensors the infinitesimal action is minus the sum of
# actions in the two ordered-pair spaces. Contract the differentiated cyclic identity.
def comm(e,a):
    T=u*L[:,4*e+a].reshape(4,4)
    K=s.kronecker_product(T,s.eye(4))+s.kronecker_product(s.eye(4),T)
    return -(K.T*L+L*K)*u[e,e]
J={(e,a):comm(e,a) for e,a in pairs if e!=a}
B=s.Matrix([[-sum((J[e,a][4*b+e,4*c+d] if e!=a else 0)+(J[e,b][4*e+a,4*c+d] if e!=b else 0)
                   for e in D) for c,d in pairs] for a,b in pairs])
left=s.Poly(trace(C,B*H),*x)
right=s.Poly(trace(C,C*C),*x)
if right.is_zero or left!=-3*right: raise ArithmeticError(left+3*right)
print("Null-wave Weyl span",len(basis),"full cubic support",len(right.terms()),"all 220 cubic coefficients of residual zero")
fields=[units(i,j) for i in D if i for j in range(i,4)]
def jets(q): return [curvature(q,h) for h in fields]
def ein(js):
    return sym(s.Matrix([[-trace(f,j[3])/2 for j in js] for f in fields]))
def vertex(W,l,r,tuned=True):
    lower=W*H.inv()
    M=s.Matrix([[lower[4*a+c,4*b+d] for c,d in pairs] for a,b in pairs])
    def entry(z,t):
        X,S,f,_=z; Y,T,h,_=t
        cubic=3*(trace(W*X,Y)+trace(W*Y,X))/s.Integer(2)
        if not tuned: return cubic
        return cubic-6*(S.reshape(1,16)*M*T.reshape(16,1))[0]+(f*trace(W,Y)+h*trace(W,X))/2
    return sym(s.Matrix([[entry(z,t) for t in r] for z in l]))
q=[1,0,0,0]
F=jets(q); A=ein(F)
z,a,b=s.symbols('z a b')
W=curvature(q,s.diag(0,3,-4,1))[0]
X=vertex(W,F,F,False)
equal(vertex(W,F,F),s.zeros(6))
d=s.Poly((A+z*X).det()/A.det(),z)
if d.degree()!=5: raise ArithmeticError(d)
print("Type I ratio",s.factor(d.as_expr()),"d",d.degree(),"D",[4+(2+2*r)*d.degree() for r in range(4)])
for Z in basis: equal(vertex(Z,F,F),s.zeros(6))
def electric_forms():
    r,t0,t1,t2,t3,t4,e0,e1,e2,e3,e4=s.symbols('r t0:5 e0:5')
    T=s.Matrix([[t0,t2,t3],[t2,t1,t4],[t3,t4,-t0-t1]])
    E=s.Matrix([[e0,e2,e3],[e2,e1,e4],[e3,e4,-e0-e1]])
    W=curvature(q,s.diag(0,-4*E))[0]
    D,S,f,_=curvature(q,s.diag(0,T+r*s.eye(3)/3))
    lower=W*H.inv()
    M=s.Matrix([[lower[4*a+c,4*b+d] for c,d in pairs] for a,b in pairs])
    X=3*trace(W*D,D)
    Y=(S.reshape(1,16)*M*S.reshape(16,1))[0]
    Z=2*f*trace(W,D)
    equal(X,-3*(E*T*T).trace())
    equal(Y,-(E*T*T).trace()/2-r*(E*T).trace()/3)
    equal(Z,-4*r*(E*T).trace())
    print("All three electric formulas agree")
electric_forms()
# Independent directional derivative by central difference (quadratic left hard curvature).
V=s.zeros(6)
for i,(c,t) in enumerate(((a,-b),(-b,-a)),1):
    P=curvature([0,1,0,0],(s.Matrix([1,0,0,1])*s.Matrix([[1,0,0,1]])))[0]
    Q=curvature([0,0,1,0],(s.Matrix([1,0,0,1])*s.Matrix([[1,0,0,1]])))[0]
    U=curvature([0,1,1,0],(s.Matrix([1,0,0,1])*s.Matrix([[1,0,0,1]])))[0]-P-Q
    Z=c*(P-Q)+t*U
    v=q[:]; v[i]=1; w=q[:]; w[i]=-1
    V+=(vertex(Z,jets(v),F)-vertex(Z,jets(w),F))/2
equal(V,-V.T)
ratio=s.factor((A+z*V).det()/A.det())
equal(ratio,(1+144*(a*a+b*b)*z*z)**2)
print("All ten frozen directions vanish. Gradient ratio",ratio,"bound",[4+(1+2*r)*4 for r in range(4)])
metric(units(0,1)+units(2,3)/2)
fields=[units(2,3),units(0,0),units(0,3),units(0,2),units(2,2),units(3,3)]
p,k,l,y,x=s.symbols("p k l y x",nonzero=True)
swap=s.Matrix([[0,1],[1,0]])
def null(v,w):return s.Matrix([-2*v*w/p,p,v,w])
def soft(q):
    W=curvature(q,units(0,0))[0]
    # complex Lorentz Hodge star with volume i/2
    star=s.Matrix([[s.I*s.LeviCivita(a,b,c,d)/4 for c,d in pairs] for a,b in pairs])*H
    eig=s.I if star*W==s.I*W else -s.I
    equal(star*W,eig*W)
    return W,eig
def solve(q):
    F=jets(q); A=ein(F)
    C=s.diag(A[:4,:4].inv(),s.zeros(2))
    U=(s.eye(6)-C*A)[:,4:]
    equal(sym(U.T*A*U),swap*(q.T*u*q)[0])
    return F,sym(U),C
t=s.Matrix([0,0,k,0]); v=s.Matrix([0,0,0,l])
c,h=s.symbols('c h',real=True)
W,e=soft(t); Z,f=soft(v)
equal((c+h*e)*(c+h*f),c*c+h*h)
for shift,R in [(t,W),(v,Z)]:
    q=null(x,y); F,U,_=solve(q); L,T,_=solve(q+shift)
    first=sym(swap*T.T*vertex(R,L,F)*U)
    equal(first,-48*p*p*s.Matrix([[0,shift[2]**4],[shift[3]**4,0]]))
    print("Physical flip",first,"dual",e if shift==t else f)
q=null(-k-k*y/l,y)
Fin,Ui,_=solve(q)
out=q+t+v
Fout,Uo,_=solve(out)
equal((out.T*u*out)[0],0)
for tuned in (True,False):
    res=s.zeros(2)
    for shift,R,S in [(t,W,Z),(v,Z,W)]:
        m=q+shift; F,U,C=solve(m)
        input1=sym(vertex(R,F,Fin,tuned)*Ui)
        output2=sym(swap*Uo.T*vertex(S,Fout,F,tuned))
        # Remainder of second interaction as a function of its incoming time.
        # Move BOTH arguments when changing the time, then divide the difference.
        m0=null(m[2],m[3]); o0=m0+(out-m)
        F0,U0,_=solve(m0); O0,V0,_=solve(o0)
        rem=sym(swap*V0.T*vertex(S,O0,F0,tuned)*U0)
        div=sym((output2*U-rem)/(m.T*u*m)[0])
        res-=sym((output2*C+div*swap*U.T)*input1)
    res=sym(res/(p**4*k**3*l**3))
    expected=-576*s.eye(2)
    if not tuned: expected+=96*s.diag(1+y/l,-y/l)
    equal(res,expected)
    print("Tuned",tuned,"mixed",res,"parity product",s.expand((c+h*e)*(c+h*f)))
print("CURVATURE COMPLETE")
