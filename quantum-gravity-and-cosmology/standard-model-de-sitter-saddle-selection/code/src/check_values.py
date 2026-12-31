"""Numerical cross-check from extremal toric moments, stationary action, and calibrated heat traces."""
from mpmath import mp as m
import sympy as s
m.dps=126
def out(tag,x):
    print('value',tag,m.nstr(x,115))
def heat(tag,d,chi,v):
    # For A linear in chi,v reconstruct from the two locally symmetric tests.
    prod=(chi-2*v)*3/8
    sphere=v-2*prod/3
    for name,w,b,n in [('grav',0,0,0),('SMformal',45,12,4),('BL',48,13,4)]:
        negA=sphere*(2284+2*n+11*w+124*b)/180+prod*(196-2*n-w+76*b)/90
        out(tag+'_'+name,(d+negA)/2)
e,r=s.symbols('e r')
def moment(k):
    return s.integrate(r**(k+1),(r,0,1-e))+s.integrate((2-2*e-r)*r**k,(r,1-e,1))
mom=[moment(i) for i in range(3)]
gram=s.Matrix(2,2,lambda i,j:mom[i+j])
rhs=2*s.Matrix([3-2*e,2-2*e])
calabi=s.factor(rhs.dot(gram.inv()*rhs))
num=s.factor(s.diff(calabi,e)).as_numer_denom()[0]
print('CLW Calabi / (2pi)^2',calabi,'derivative numerator',num)
if s.Poly(num,e).count_roots(0,s.Rational(1,2))!=1: raise ArithmeticError
eps=s.nsolve(num,e,0.49,prec=125)
volume=(7-m.mpf(str(calabi.subs(e,eps)))/12)/4
out('epsCLW',m.mpf(str(eps)))
out('vCLW',volume)
out('VCLW',24*m.pi**2*volume)
heat('CLW',2,5,volume)
heat('S4',10,2,m.mpf(1))
heat('Product',6,4,m.mpf(2)/3)
heat('Quotient',4,2,m.mpf(1)/3)
heat('CP2',8,3,m.mpf(3)/4)
def v(u): return (1+4*u-u*u)**2/(8*u*(3-u*u))
def w(u): return 2*u/(1+u*u)
def S(u,j,k): return ((j+k)**2*w(u)+(j-k)**2/w(u))/16
def X(u,j,k): return 3*m.diff(v,u)/m.diff(lambda a:S(a,j,k),u)
n=m.findroot(lambda y:m.diff(v,y),m.mpf('.3'))
out('nu',n)
out('N2',m.sqrt(v(n)*9/8/n/(3-n*n)))
out('R',(1+w(n))/(1-w(n)))
out('v',v(n))
out('V',24*m.pi**2*v(n))
out('GL_I',-3*m.pi*v(n))
heat('Page',4,4,v(n))
for k,tag in [(1,'Plus'),(-1,'Minus')]:
    for j in [1,3]:
        out('flux%d_%d'%(j,k),m.pi*S(n,j,k))
    out('slope'+tag,m.pi*m.diff(lambda a:S(a,1,k),n)/(2*m.diff(lambda a:X(a,1,k),n)))
    for i in (1,2,3):
        x=m.mpf(i)/4
        sol=m.findroot(lambda a:X(a,1,k)-x,(n,n+k/20))
        out(tag.lower()+str(i)+'_nu',sol)
        out(tag.lower()+str(i)+'_delta',m.pi*(S(sol,1,k)-3*(v(sol)-v(n))/x))
fold=m.findroot(lambda a:m.diff(lambda y:X(y,5,1),a),(.50,.51))
out('foldNu51',fold)
out('foldX51',X(fold,5,1))
out('plusCross',X(m.mpf('.5'),1,1))
out('threeCross',X(m.mpf('.5'),3,1))
for k in (1,2,3,7): out('threshold_over_alpha'+str(k),m.mpf(1)/k**2)
for k in (1,3,5):
    out('pureIndex'+str(k),3*sum((t-1)*(t+1)//8 for t in [k]*12+[3*k]*4))
