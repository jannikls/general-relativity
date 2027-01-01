if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""GRS specialization, separation, multipoles and census. Run from scratch root."""
import csv,math
from fractions import Fraction
from flint import arb as R, ctx
import sympy as s
ctx.prec=192
ctx.threads=1
def check(ok,*why):
    if not ok: raise ArithmeticError(why)
def zero(label,quantity):
    check(s.cancel(quantity)==0,label)
    print('zero:',label)
Q=s.Rational
r,c,v,y,om,m=s.symbols('rho c v y omega m',real=True)
x=r-1
S2=1-c**2
Delta=r**2-1
F=Delta+4*S2
for p,a,b in [(5,Q(2,3),Q(10,3)),(49,Q(23,1120),Q(10643,10080))]:
    h=p-3
    q=Q(3*(p+1),h)
    S=s.sqrt(a*b)
    C=s.sqrt((a+1)*(b+1))
    M=(p+q*(1+a+b))/2
    J=s.sqrt(12*p*q)*C
    charges=[Q(p*(p*p+3),p+q),q*(q*q+3)/(p+q)*C*C,q*q*a*(1+a),q*q*b*(1+b)]
    A=F+2*p*(x+4*(1+c))
    B=F+2*q*(x+4*(1-c))
    C0=4*q/s.sqrt(p+1)*(x+(p+1)*(1-c))
    G=s.cancel((A*F-C0**2)/B)
    V0=-6*s.sqrt(Q(p+1,p*h**3))*(F+2*p*(r+p+(p+1)*c))/A
    H1,H5=[A+(A-G)*k for k in (a,b)]
    E=s.expand(A*B*C**2-A*F*(a+b+2*a*b)+G*F*a*b)
    print('p q M J^2 named charges',p,q,M,s.simplify(J**2),charges)
    if p==5:
        dy,dz=3*s.sqrt(130)/22,-s.sqrt(1560)/110
        raw=A*(dy-S*V0*dz)**2-G*(1-C*C0/G*dz)**2+H1*H5*F/(A*G)*dz**2
        N=s.cancel(raw)
        zero('GRS raw witness after cancellation',1210*N+937*F+9430*x+200*(1-c)+320)
        zero('positive gap',A-G-72-18*(x+4*(1-c)))
        zero('Schur determinant',E*G+A*C0**2*C**2-F*H1*H5)
        for corner in [1,-1]:
            at={r:1,c:corner}
            print('c =',corner,'N, HH, E, -G',*[t.subs(at) for t in (N,H1*H5,E,-G)])
        # Densitized inverse of the t,phi block in 4D in (rho,c) coordinates.
        shift=2*J*x*S2/F
        h0=F/s.sqrt(E)
        g=s.Matrix([[-h0,-h0*shift],[-h0*shift,Delta*S2/h0-h0*shift**2]])
        zero('t-phi determinant',g.det()+Delta*S2)
        potential=-s.sqrt(E)*(s.Matrix([[-om,m]])*g.adjugate()*s.Matrix([-om,m]))[0]/(-Delta*S2)
        split=om**2*(r**2+100*r+1443-4*c*c-320*c)+2*(m-J*om)**2/(r+1)-2*m**2/x-m**2/S2
        zero('densitized wave potential',potential-split)
        zero('weight',E*(r+1)-4*J**2*x*S2-F*((r+1)*(r**2+100*r+1443-4*c*c-320*c)+7800))
        U=s.series(-s.log((E/F**2).subs(r,1/v))/4,v,0,3).removeO().expand()
        QQ=2*U.coeff(v,2).subs(c,0)
        sigma=QQ-M**2-3
        dip=Q(5,96)*(2*QQ+sigma)/M**2
        print('U, induced, Q^2/M^2, scalar^2, B',U,QQ-sum(charges),QQ/M**2,sigma,dip)
        check([QQ-sum(charges),QQ/M**2,sigma,dip]==[120,Q(356,125),1152,Q(589,1500)])
    else:
        UB=2*(4*C*C+S*S)
        print('south denominator upper square',UB,'vs',p+1)
        check(UB<p+1)
    # Direct centered spherical expansion, analytic coefficients through v^4.
    # (rho/R)^4 - T (rho/R)^2 + 4v^2 Y^2 = 0, Y = y+delta v.
    delta=-2*(q*(1+a+b)-p)/M
    Y=y+delta*v
    T=1+2*delta*y*v+(4+delta**2)*v*v
    def tr(expr):
        return s.series(expr,v,0,5).removeO().expand()
    lam=tr(s.sqrt((T+s.sqrt(T*T-16*v*v*Y**2))/2))
    cost=tr(Y/lam)
    def scaled(poly,power):
        return tr(sum(k*v**(power-i)*lam**i*cost**j for (i,j),k in s.Poly(poly,r,c).terms()))
    F0,E0=scaled(F,2),scaled(E,4)
    Hinv=tr(1/s.sqrt(E0))
    tt=tr(-F0*Hinv)
    tp=tr((lam-v)*v**2*Hinv/(lam**2-4*v*v))
    mass=[tt.coeff(v,k+1).coeff(y,k)/2/s.LC(s.legendre(k,y),y) if k else tt.coeff(v,1)/2 for k in range(4)]
    current=[tp.coeff(v,k+1).coeff(y,k-1)/s.LC(s.legendre(k,y),y) for k in range(1,4)]
    kappa=-M*mass[2]/J**2
    ratio=-M**2*current[2]/J**2
    print('center shift, M0..3, S1..3/J, kappa, S3/K',delta,mass,current,kappa,ratio)
    check(mass[:2]==[M,0] and kappa==1 and (p!=5 or ratio==-Q(217,39)))
def read(s):
    v=Fraction.from_float(float.fromhex(s))
    check((1<<64)%v.denominator==0)
    return R(v.numerator)/v.denominator
def census():
    counts=[0,0]; bad=[]; grid=0; best=R(1)
    for i,rec in enumerate(csv.reader(open('data/family.csv')),0):
        if not i: continue
        check(i==int(rec[0]))
        n=int(rec[1])
        p,a,b=map(read,rec[2:5])
        h=p+1-n*n
        check(n>1 and h>0 and a>0 and b>0)
        q=(n*n-1)*(p+1)/h
        S=(a*b).sqrt(); C=((1+a)*(1+b)).sqrt(); P=(p+1).sqrt()
        r=(h/(p*n*n)).sqrt()
        w=P/(n*C+S)
        u=r*(q*S*w/P-1)
        check(u>0 or u<0)
        slack=1-w*w-(u*u if u>0 else 0)
        check(slack>0 or slack<0)
        check(int(rec[5])==(1 if slack>0 else -1) and abs(slack-R(rec[6]))<R('1e-10')*(1+abs(slack)))
        counts[int(slack>0)]+=1
        g=float(rec[7])
        check(math.isfinite(g) and g!=0)
        grid+=int(g<0)
        if (g<0)!=(slack>0):
            bad.append(i)
            print('disagreement',i,rec,'slack',slack.str(28))
        best=min(best,abs(slack))
    check(counts==[581,581] and grid==582 and bad==[1062])
    print('direct unsquared inequalities at 192 bits, no/yes, min abs slack, grid yes',counts,best,grid)
    print('speed squared, rounded velocity lower bound',(R('.152303955')**2+R('.988420215')**2).str(20))
census()
print('PASS independent geometry')
