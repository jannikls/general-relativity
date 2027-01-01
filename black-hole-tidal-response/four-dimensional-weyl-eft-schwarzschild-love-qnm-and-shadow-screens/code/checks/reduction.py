"""Cross-check every rational JSON operator from fresh extraction, in the on-shell GR basis."""
from exact import *
I=s.I
from verified import checked
packed=checked('operators.json',open('src/operators.json','rb').read())
for l,e,j,V,dV,f,n in source:
    v=l*(l+1)-2
    k=Q(v*(v+2),12)
    W=k+6*F/(r*(v*r+6))
    U=F*(l*(l+1)/r**2-6/r**3)
    # Vector entries in the GR basis Psi-, D Psi-
    def norm(a):return tuple(map(s.cancel,a))
    def deriv(a):return norm([F*D(a[0])+(U-w*w)*a[1],a[0]+F*D(a[1])])
    def times(f,a):return norm([f*b for b in a])
    def plus(*terms):return norm(map(sum,zip(*terms)))
    y=(W,1) if e else (1,0)
    dy=deriv(y)
    ck(plus(deriv(dy),times(w*w-F*V,y))==(0,0))
    h=-2*f.subs(r,2)
    u=s.cancel((f+h*D(F))/F+n)
    logder=2*I*w*u.subs(r,2)*D(F)
    def change(a):return plus(times(u,deriv(a)),times(logder,a))
    pot=s.cancel(D(F*V)*h+f*V+F*dV)
    a=plus(deriv(change(y)),change(dy),times(-pot,y))
    if e:a=plus(times(W,a),times(-1,deriv(a)))
    # Convert the JSON series action back to D acting on the full wave.
    X=s.symbols('X')
    def unpack(pair):
        m,co=pair
        p=sum((Q(b)+I*Q(c))*X**d*w**i for d,i,b,c in co)
        return s.cancel((p/(v+3-3*X)**m).subs(X,F))
    J1,J0=map(unpack,packed[f'{l}{e}{j}'])
    eq(a[1],J1/2)
    eq(a[0]+I*w*(1-8/r**2)*a[1],F*J0/r**2)
    print('operator matches',l,e,j)
# GR action on X^n via X^-n conjugation
m=s.symbols('m')
for L in [6,12]:
    Z=4*I*w
    g=I*w*(1-8/r**2)+m*D(F)
    poly=s.cancel((g*g+F*D(g)+w*w-F*(L/r**2-6/r**3))*r**2/F)
    eq(poly,m*(m-Z)/F+3-L-2*(m-Z)*(m+1-Z)+((m+1-Z)**2-4)*F)
    print('GR tridiagonal identity',L)
