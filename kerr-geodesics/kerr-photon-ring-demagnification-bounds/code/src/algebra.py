"""Exact rational certificates. Positive orthant maps cover closed boxes."""
import sympy as s
import itertools
r,l,k,t=s.symbols('r l k t', positive=True)
Q=s.Rational
def pos(name,p,*box):
    p=s.cancel(p)
    sign=s.sign(s.denom(p).subs([(v,a) for v,a,b in box]))
    for i,base in enumerate(s.fraction(p)):
        f=base*sign
        for v,a,b in box:
            x=s.Dummy()
            poly=s.Poly(f,v)
            f=sum(c*(a+b*x)**j[0]*(1+x)**(poly.degree()-j[0]) for j,c in poly.terms())
            f=s.expand(f).subs(x,v)
        coef=s.Poly(f,*[v for v,a,b in box]).coeffs()
        assert min(coef)>0,(name,i,min(coef))
        # For a strictly positive value even on closed faces check all corners.
        for point in itertools.product(*[[(v,a),(v,b)] for v,a,b in box]):
            assert (base*sign).subs(point)>0,(name,i,point)
    print('positive',name,s.factor(p) if len(box)==1 else 'bivariate',flush=True)
B=r*r*(3-r)/(r+1)
Y=(r*r-1)/(r*r-3)
q=(3*Y-2)/2
D=8*r**3/(27*(r*r-1))
assert s.simplify(Y-r*(r-1)**2/((r-1)**3+1-B))==0
# sqrt((4q²-1)/3) between q+(q-1)/6 and q+(q²-1)/(6q).
for name,f in [('polar-low',1-1/(q+(q-1)/12)-Q(21,10)*(1-D)),('polar-high',3*(1-D)-1+1/(q+(q*q-1)/(8*q)))]:
    pos(name,s.cancel(f/(3-r)),(r,Q(241,100),3))
fams=[('RN',3/(1+2*t), (1-t)/3,1-2*t,Q(1,4)),('Hayward',3/(1+t)**2,(1-2*t)/3,1-6*t/(1+t),Q(8,125)),('Bardeen',3/(1+t)**Q(5,2),(1-2*t)/3,1-5*t/(1+t),Q(14,125))]
for name,R,A,U,T in fams:
    d=s.cancel(R**2/(27*A))
    pos(name+' size',(1-d)/t,(t,0,T))
    pos(name+' monotone',-d.diff(t),(t,0,T))
    test=1-U-3*(1-d) if name=='Hayward' else Q(21,10)*(1-d)-1+U
    pos(name+' separator',test/t**(2 if name=='Hayward' else 1),(t,0,T))
    metric={'RN':1-2/r+l/r**2,'Hayward':1-2*r**2/(r**3+2*l),'Bardeen':1-2*r*r/(r*r+l)**Q(3,2)}[name]
    m=3 if name=='Hayward' else 2
    param=t*R**m/(2 if m==3 else 1)
    for expr in [metric-A,2*metric-r*metric.diff(r),metric-r**2*metric.diff(r,2)/2-U]:
        val=expr.subs(l,t*r**m/(2 if m==3 else 1)).subs(r,R)
        assert s.simplify(s.powdenest(s.factor(val),force=True))==0,val
    if name!='RN': assert param.subs(t,T)>Q(16,27)
    pos(name+' parameter',param.diff(t),(t,0,T))
n=(r-l)**3*(r-2+3*l)
d=n+2*r**3-l*r**2
a=n/d
P=s.cancel((2*a-r*a.diff(r))*d**2/(2*(r-l)**2))
coeff=s.Poly(s.expand(P.subs(r,r+2-3*l)),r).all_coeffs()
L=(l,0,Q(1,10))
for j,c in enumerate(coeff):
    pos('IE Descartes '+str(j),c if j<4 else (-c/l if j==4 else -c),L)
for edge,sign in [(Q(33,10),1),(Q(7,2),-1)]:
    pos('IE bracket '+str(edge),sign*P.subs(r,3-edge*l)/l,L)
pos('IE denominator',4*(2-3*l)*(5-6*l)-(6-8*l)**2,L)
D=r**2/(27*a)
U=a-r*r*a.diff(r,2)/2
for name,f in [('size',(1-D)/l),('monotonic',a.diff(l)),('U positive',U),('U deficit',(1-U)/l),('separator',(Q(21,10)*(1-D)-1+U)/l)]:
    pos('IE '+name,s.cancel(f).subs(r,3-k*l),L,(k,Q(33,10),Q(7,2)))
for name,f,g in [('C',40/r**7,8*(27-49/r)/r**6),('Q',-1024/r**9+1408/r**10,-4608/r**9+8576/r**10),('E',(1+26/r+66/(5*r**2)+96/(5*r**3)-80/r**4)/(3*r**3),(1+1/r+52/(3*r**2)+2/r**3+16/(5*r**4)-368/(3*r**5))/r**2)]:
    dd=-3*f.subs(r,3)
    du=(3*(g-f)+f-r*r/2*f.diff(r,2)).subs(r,3)
    print('Dprime Uprime and twice the transverse coefficient (2C)',name,dd,du,du-Q(5,2)*dd)
print('PASS')
