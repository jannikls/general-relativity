"""Fresh tensor-extracted dV as sole perturbation input. SymPy only."""
import sympy as s,json,re
from sympy import Rational as Q
def ck(x,*a):
    if not x:raise ValueError(a)
def eq(x,y):
    if s.cancel(x-y)!=0:raise ValueError(x,y)
r,z,w,t=s.symbols('r z w t',positive=True)
F=1-2/r
def D(x):return s.diff(x,r)
# Compute first variation directly with independent radial jets
df0,df1,df2,dn0,dn1,dn2=s.symbols('df0:3 dn0:3')
A,B,C,H=s.symbols('A B C H')
curv=[-2/r**3,1/r**3,-1/r**3,2/r**3]
pert=[df2/2+3*D(F)*dn1/2+F*dn2,df1/(2*r)+F*dn1/r,-df1/(2*r),-df0/r**2]
c=[A,B,C,H]; u=(-A+B-C+H)/6
J=8*(-A**3-2*B**3+2*C**3+H**3)
K=4*(A**2+2*B**2+2*C**2+H**2)
Ric=2*(-A-2*B+2*C+H)
def at(x):return x.subs(dict(zip(c,curv)))
for diff in (J-96*u**3-Ric*48*u**2/2,K**2-48**2*u**4):
    eq(at(diff),0)
    for X in c:eq(at(s.diff(diff,X)),0)
def anti(x):
    if not x:return s.S.Zero
    ans=0
    for m in s.Add.make_args(s.expand(x)):
        p=m.as_powers_dict().get(r,0)
        ck(p < -1)
        ans+=m*r/(p+1)
    eq(D(ans),x)
    return ans
bgs=[]
for name,L,ref in [
    ('R3',J,[-Q(5,8),-Q(20,81),-Q(20,729),Q(1,8),Q(1,8)]),
    ('K2',K**2,[-Q(5,4),-Q(2816,6561),-Q(832,19683),Q(1,2),Q(1,4)]),
    ('dual',s.S(0),[0]*5),
    ('C3',96*u**3,[-Q(1,4),-Q(16,81),-Q(20,729),Q(1,8),Q(1,8)]),
    ('C4',48**2*u**4,[-Q(5,4),-Q(2816,6561),-Q(832,19683),Q(1,2),Q(1,4)])]:
    lin=r*r*(dn0*at(L)+sum(x*at(s.diff(L,y)) for x,y in zip(pert,c)))
    def el(a,b,c):return s.diff(lin,a)-D(s.diff(lin,b))+D(D(s.diff(lin,c)))
    f=anti(el(dn0,dn1,dn2)/2)/r
    n=anti(-el(df0,df1,df2)/(2*r))
    bgs.append((f,n))
    a=s.cancel(f+2*n*F); h=-2*f.subs(r,2)
    B0=r**2/F; B1=-r**2*a/F**2
    p=(-D(B1)/D(D(B0))).subs(r,3)
    b=(B1/(2*B0)).subs(r,3)
    temp=((D(f)+h*D(D(F)))/D(F)+n).subs(r,2)
    ent=h-at(s.diff(L,A)).subs(r,2)/2
    print(name,'df dn',s.factor(f),n,'h ph b T S',h,p,b,temp,ent)
    ck([h,p,b,temp,ent]==ref)
# Conformal map gR=(1-24/r^6)gW with areal shift -12/r^5 in both metric components
q=-24/r**6; k=r*q/2
f,n=bgs[3]; g,m=bgs[0]
eq(g,f-k*D(F)+F*(2*D(k)-q))
eq(g+2*m*F,f+2*n*F-k*D(F)+q*F)
# Rational Kerr integral, transform u -> tan(theta), or integrate by rational partial fractions
for p,amp in [(9,96*s.re((1+s.I*z)**-9)),(12,(48*s.re((1+s.I*z)**-6))**2),(12,(48*s.im((1+s.I*z)**-6))**2)]:
    from sympy.integrals.rationaltools import ratint_ratpart
    y=s.cancel(-amp*(1+z*z)*(1-z**(p-4))/(4*(p-4)))
    a,b=ratint_ratpart(*s.fraction(y),z)
    eq(b,s.S.Zero); eq(s.diff(a,z),y)
    print('Kerr shift',a.subs(z,1)-a.subs(z,0))
rows=[s.sympify(v,locals={'r':r,'w':w}) for v in re.findall('extracted V1 (.*)',open('extract.log').read())]
ck(len(rows)==12)
# 1/r coordinate. Construct horizon solutions by a linear coefficient solve
def sol(l,e,V):
    den=(l*(l+1)-2)*r+6 if e else s.S.One
    a=s.symbols('a:'+str(l+1+e))
    p=(s.LC(den,r)*r**len(a)+sum(b*r**i for i,b in enumerate(a)))/den
    num=s.cancel(D(F*D(p))-V*p).as_numer_denom()[0]
    values=s.solve(s.Poly(num,r).all_coeffs(),a,dict=True)
    ck(len(values)==1 and len(values[0])==len(a))
    return s.cancel(p.subs(values[0]))
def dz(x):return s.cancel(-z*z*s.diff(x,z))
def toz(x):return s.cancel(x.subs(r,1/z))
def ser(x,n):return s.series(x,z,0,n).removeO().expand()
# independent primitive of the compactified density via linear partial fractions
def integrate(y):
    val=s.S.Zero
    for term in s.Add.make_args(s.apart(y,z)):
        num,den=s.fraction(term)
        if not den.has(z):
            val+=term*z/(term.as_powers_dict().get(z,0)+1)
            continue
        ck(not num.has(z))
        root,order=next(iter(s.roots(den,z).items()))
        ck(order==s.degree(den,z))
        f=num/s.LC(den,z)
        val+=f*(s.log(z-root) if order==1 else (z-root)**(1-order)/(1-order))
    eq(s.diff(val,z),y)
    return val.subs(z,Q(1,2))-val
edge=s.limit(720*(t*(t+1)-6)/(4-2*t),t,2)
eq(edge,s.Integer(-1800))
expect=[[-20,-Q(432,25),Q(96,5)],[28,Q(1008,25),0],[Q(4800,7),-Q(6672,7),Q(4128,7)],[-960,1584,0]]
source=[]
for i,l in enumerate([2,2,3,3]):
    e=i%2; L=l*(l+1); v=L-2
    V=(v*v*L*r**3+6*v**2*r**2+36*v*r+72)/(r**3*(v*r+6)**2) if e else L/r**2-6/r**3
    Y=toz(sol(l,e,V))
    norm=Q(l*(l-1),2*(l+1)*(l+2))
    print(l,e,'Y',s.factor(Y))
    for j,(f,n) in enumerate(bgs[:3]):
        dV=rows[3*i+j]
        source.append((l,e,j,V,dV,f,n))
        y=s.cancel(Y*(dz(toz(f+n*F)*dz(Y))-toz(dV.subs(w,0)-n*V)*Y)/z**2)
        J=integrate(y)
        if l==3 and j==0:
            answer=norm*ser(y,0).coeff(z,-1)/7
            # integrate H' term by term, treating log z via integration by parts
            a=ser(ser(J,1)*ser(1/(z*z*(1-2*z)*Y*Y),9),7)
            h=0
            for term in s.Add.make_args(a):
                p=term.as_powers_dict().get(z,0)+1
                h+=z/p*(term-term.coeff(s.log(z))/p)
            raw=ser(h*ser(Y,0),4).coeff(z,3)*norm
            log=s.symbols('logR')
            raw=s.simplify(s.expand_log(raw,force=True).subs(s.log(z),-log-s.log(2)))
            eq(raw,answer*log+(Q(944406,875) if e else -Q(31236,49)))
            print(l,e,j,'raw',raw,'slope',answer)
        else:
            un=s.limit(J,z,0,dir='+')*norm/(2*l+1)
            answer=un+(edge/60 if i==1 and j==0 else 0)
            print(l,e,j,'raw',un,'final',answer)
        eq(answer,expect[i][j])
x,y,zeta=s.symbols('x y zeta')
B,E,Q3,P=[s.Matrix(a).dot(s.Matrix([x,y,zeta])) for a in expect]
eq(5*E+7*B,2016*y/25+672*zeta/5)
eq(E+Q(5103,5)*(-20*x/729-832*y/19683),-1904*y/675)
eq(B.subs({x:0,y:-y,zeta:-4*zeta}),432*y/25-384*zeta/5)
eq((21*Q3-645*B+220*E).subs(x,0),s.S.Zero)
eq((7*P-275*E).subs(x,0),s.S.Zero)
eq(5*P.diff(x)+7*Q3.diff(x),s.S.Zero)
eq(-Q(31236,49)+39,-Q(29325,49))
print('identities OK; B at x=0 y=1 z=1/2,1',*[B.subs({x:0,y:1,zeta:u}) for u in (Q(1,2),1)])
