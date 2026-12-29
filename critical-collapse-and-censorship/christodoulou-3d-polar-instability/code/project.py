from weyl import *
z,h,G,l,t,T,j,w=S.symbols('z h G l t T j w')
jet={r:1,b:1,g:G,g.diff(r):G*h*h,g.diff(u):G*z*h*h/2,b.diff(r):G-1,b.diff(u):z*(G-1)/2,
     U:w,U.diff(r):j,U.diff(u):z*(j+(l+1)*w)/2,
     v:S.Symbol("v"),c:S.Symbol("c"),c.diff(r):t,c.diff(r,2):T-t,c.diff(u):z*(l*c+t)/2,c.diff(u,r):z*(l*t+T)/2,
     c.diff(u,2):z**2*(l*(l+1)*c+(2*l+1)*t+T)/4}
def reduced(e):
    return S.cancel((e/Y.diff(x,2).subs(x,0)).xreplace(jet))
def residual():
    a,rho,B=[S.Function(i)(u,r) for i in ('a','rho','B')]
    xi=[a*Y,rho*Y,B*s*Y.diff(x),S.Integer(0)]
    M=S.diag(-g*b,0,r*r/s,r*r*s)
    M[0,1]=M[1,0]=-g
    def lie(i,j):
        return sum(xi[k]*M[i,j].diff(X[k])+M[i,k]*xi[k].diff(X[j])+M[k,j]*xi[k].diff(X[i]) for k in I)
    def adv(e):return a*e.diff(u)+rho*e.diff(r)
    zero(lie(1,1)+2*g*a.diff(r)*Y)
    zero(lie(1,2)-(r*r*B.diff(r)-g*a)*Y.diff(x))
    trace=(s*lie(2,2)+lie(3,3)/s)/(2*r*r)
    zero(trace.subs(Y.diff(x,2),(2*x*Y.diff(x)-L*Y)/s)-(2*rho/r-L*B)*Y)
    zero((lie(2,2)-lie(3,3)/s**2)-2*r*r*B*Y.diff(x,2))
    dm=adv(g)/g+a.diff(u)+rho.diff(r)+b*a.diff(r)
    dv=adv(b)/b+a.diff(u)-rho.diff(r)+2*rho.diff(u)/b-b*a.diff(r)
    zero(lie(0,1)+g*dm*Y)
    zero(lie(0,0)+g*b*(dm+dv)*Y)
    zero(lie(0,2)+(g*(b*a+rho)-r*r*B.diff(u))*Y.diff(x))
    zero(sum(xi[k]*F.diff(X[k]) for k in I)-adv(F)*Y)
    # orbit compensator X_a = h_a - r^2 partial_a c / 2
    for i in (0,1):
        zero(lie(i,2)/Y.diff(x)-r*r*B.diff(X[i])-M[i,0]*a-M[i,1]*rho)
    print('Lie derivative rr, rA, trace, shear, m, v, U, scalar and compensator PASS')
def verify():
    residual()
    gauge()
    bg,(p0,p2,p4),Ric=polar()
    a,V=S.symbols('c v')
    zero(4*reduced(p0)-T-(1-h*h)*t)
    m0=S.Symbol('m')
    H=G+(1-z)*h*h+l*z
    TT=((z*(l+1)-G)*t+z*l*a+2*j+4*w-2*G*m0)/(1-z)
    P4=(1-z)*(1-H)*t-2*(1-z)*(j+G*m0)-4*G*V+(H-2)*(4*w+z*l*a)
    zero(16*G**2*reduced(p4).subs(c,a).subs(T,TT)-P4)
    k,Dh=S.symbols('k Dh')
    bgjet={**jet,b.diff(r,2):G*h**2-2*(G-1),
        g.diff(r,2):G*(h**4+2*h*Dh-h**2),g.diff(r,u):G*z*(h**4+2*h*Dh)/2}
    zero((bg.xreplace(bgjet)-(G-1)/(2*G)-(h*h-z*(k+h)*h)/(6*G)).subs(Dh,(z*k+(z-G)*h)/(1-z)).subs(G,1+k*k-(1-z)*(k+h)**2))
    grad=S.Matrix([z*(k+h)/2,h,0,0])
    for e in Ric.xreplace(bgjet)-2*grad*grad.T:
        zero(e.subs(Dh,(z*k+(z-G)*h)/(1-z)).subs(G,1+k*k-(1-z)*(k+h)**2))
    # Replace angular derivatives after tensor construction.
    y0=Y.subs(x,0)
    p2=S.cancel(p2.xreplace({Y.diff(x,2).subs(x,0):-L*y0,Y.diff(x,4).subs(x,0):L*(L-6)*y0})/y0)
    cov=S.Matrix([-r*r*(U+c.diff(u)/2),-r*r*c.diff(r)/2])
    Xbase=S.Matrix([[-g*b,-g],[-g,0]]).inv()*cov
    invariant=p2-sum(Xbase[i]*bg.diff(X[i]) for i in (0,1))
    with open('weyl_exact.txt','w') as fp:
        for label,e in zip(('background Psi2','delta Psi0','delta Psi2 / Y','compensated delta Psi2 / Y','delta Psi4'),(bg,p0,p2,invariant,p4)):
            print(label,e,file=fp)
    print('Raw 4D Weyl, trace checks, NP extreme reductions and CSS Psi2 PASS')
if __name__=='__main__':verify()
