"""Exact comparisons of emitted expressions with unsimplified coefficients.
The tests involve independent indeterminates. No floating point substitutions.
"""
import re,ast
import sympy as S
from generate import read,emit,main
main()
count=0
def eq(a,b):
    global count
    assert S.cancel(a-b)==0,(a,b)
    count+=1
def formula(group,key,**env):
    # Parse emitted arithmetic back. Real and imaginary projections are
    # independent coordinates, and abs is an uninterpreted positive cost.
    s=emit(read(group)[key])
    s=re.sub(r'(\w+)\.(im|re)\(\)',r'\1_\2',s).replace('p.B','B').replace('g.','geom_')
    s=s.replace('(slope?Arb(0):sign*UW_im)','(sign*UW_im)')
    tree=ast.parse(s,mode='eval')
    d={v.id:S.Symbol(v.id) for v in ast.walk(tree) if isinstance(v,ast.Name)}
    d.update(sq=lambda a:a*a,square=lambda a:a*a,abs=S.Abs,sqrt=S.sqrt,root=S.sqrt,
        R=lambda a,b=100:S.Rational(a,b),J=lambda v:v,area=lambda r:r**2+S.Symbol('a')**2,
        dec=lambda v:S.Rational(v,100))
    d.update(env)
    return eval(compile(tree,'expression','eval'),{'__builtins__':{}},d)
def sym(s):return S.symbols(s)
x,c,H,h,r,d,e,M,Q,k,K,P,A,y,t,B,W,O,q,dt,rm,PR,m,w=sym('x c H h r d e M Q k K P A y t B W O q dt rm PR m w')
for group in ('rows','paths'):
    f=lambda key,**kv:formula(group,key,**kv)
    den=1+x+x*x+c*(1+x+c)+H
    eq(f('h',d=1+x+c),1/den)
    eq(f('M',h=1/den),(1+x)*(1+c)*(x+c)/(2*den))
    eq(f('q',h=1/den),x*c*(1+x+c)/den-H)
    eq(f('U'),(M*e-q*r)/(Q*P))
    eq(f('K'),h*(r-x)*(r+d))
    eq(f('L' if group=='paths' else 'shift',delta=y),y*K/(2*A)*2*Q*(M*r-q)*(H+e)/(k*P))
f=lambda key,**kv:formula('paths',key,**kv)
eq(f('U_3',P=r*r-e,q=Q**2),f('U',P=r*r-e,q=Q**2))
eq(f('C1',K=h*(r-x)*(r+d)),3*y*dt*(1/(r-x)+1/(r+d)-4*r/P)/4)
eq(f('C0'),S.Rational(3,4)*B*(1-2*t)+sym('C1'))
Z=(H+e)*y*w-O*PR*m
eq(w*f('F')+m*f('f'),B*((r*r+H)*w+m*O*(t-S.S.Half)*(r+rm))/K+2*q*y*dt*Z/(k*P))
eq(w*f('G')+m*f('g_2'),2*Q*(M*r-q)*W*Z/(k*P))
i,Oi,Pi,rat=sym('i Oi Pi rat')
eq(f('f_2'),Oi*((i+r)*rat/K-y*dt*2*q*Pi/(k*P)))
eq(f('g_3'),-2*Q*(M*r-q)*W*(-Oi*Pi)/(k*P))
# Imaginary current, both orientations. Compute the trace and the
# squared Pauli length before expanding in components.
L,j,u,wr,wi,gr,gi,ur,ui,tr,ti,ci,fr,hm=sym('L j tilt W_re W_im g_re g_im UW_re UW_im TW_re TW_im ci f_re hm')
for eps in [-1,1]:
 for sign in [-1,1]:
    n=S.Matrix([-eps*u,sign,0])
    R=S.Matrix([-ti-eps*j*gr,sign*L*wr+ur,0])
    I=S.Matrix([tr-eps*j*gi,sign*L*wi+ui,ci+eps*j*fr])
    vec=I.cross(n)-j*hm*n
    kv=dict(eps=eps,sign=sign)
    rr=f('rr_2',rr=f('rr'),**kv)
    s3=f('s3_2',s3=f('s3',**kv))
    s12=f('s12_2',s12=f('s12',**kv))
    eq(rr,n.dot(R))
    eq(f('det',rr=rr,s3=s3,s12=s12),n.dot(R)**2-vec.dot(vec))
T,U,K1=sym('T U K1')
g=f('g')
alpha=S.Rational(3,2)-2*S.I*O*m/K1
D=((L+U)**2+(S.I*T+g*m)**2)/K1-alpha**2
eq(D.expand().coeff(m,2),g*g/K1+4*(O/K1)**2)
eq(D.expand().coeff(m,1),S.I*(2*T*g+6*O)/K1)
eq(D.subs(m,0),((L+U)**2-T**2)/K1-S.Rational(9,4))
for key,cond in {'require_6':'sq(R(173)-U)-sq(T)>R(245)*K1&&sq(R(227)+U)-sq(T)>R(245)*K1',
'require_7':'sq(g)/K1+4*sq(O/K1)>R(45)&&abs(6*O+2*g*T)<R(12)*K1',
'keep':'Y-X','keep_2':'R(45)*X-abs(W.im())','keep_3':'R(35)*X-abs(f.im())-abs(g.im())',
'keep_4':'R(125)*X-abs(C0.re())-abs(TW.re())-abs(UW.im())'}.items():assert emit(read('paths')[key])==cond
f=lambda key,**kv:formula('rows',key,**kv)
p=r*r-e
eq(f('Up',U=f('U',P=p,q=Q**2),P=p),S.diff(f('U',P=p,q=Q**2),r))
eq(f('gp',P=p,g=f('g')),p*S.diff(f('g')/p,r))
eq(f('Kp'),S.diff(f('K'),r))
N,F,g,cost,zeta,delta,Kp,Up,gp=sym('N F g cost zeta delta Kp Up gp')
poly=(F+S.Rational(65,100)*N)**2+(j+N)**2*g*g-T*T-2*K+2*zeta*delta*(Kp-3*r*K/P)-cost*(2*S.Abs(Up)+(j+N)*S.Abs(gp))
eq(poly.subs(N,0),f('bound'))
eq(poly.diff(N).subs({N:0,j:2}),f('keep_3'))
eq(poly.expand().coeff(N,2),S.Rational(65,100)**2+g*g)
f=lambda key,**kv:formula('damping',key,**kv)
a,r0,e2,tau,rad,b,n=sym('a r0 e2 tau rad b n')
eq(f('Ldef'),S.diff(f('Kdef'),r)/f('Kdef')-S.diff(f('area'),r)/f('area'))
beta=f('beta')
eq(f('Hs',K=lambda v:K),(1-beta**2)*f('area')/(y*(1-y)*K))
J=(r-r0)*S.sqrt(f('rad')/f('area'))
eq(f('JP',j=f('j',rad=f('rad')),Jbar=J/d,rad=f('rad')),S.diff(J,r))
Vt=sym('Vt')
eq(f('out',JP=S.diff(J,r),Jbar=J/d,j=J/(r-r0),t=(r0-1)/d,y=(r-1)/d),S.diff(J,r)/2+2*(r*J-a*S.sqrt(1+h*a*a-d*d*e2))/f('area')+n*(r-r0)*J-q*Vt)
eq(f('div'),f('w11')+sym('w')+f('w33'))
print(count,'exact reductions passed')
