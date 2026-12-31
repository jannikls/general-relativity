# Two rational identities checked with logarithmic derivatives.
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
from sympy import *
x,c,m,kap=symbols('x c m kappa');P=1-x**2;V=lambda cc:(m-2*x-cc*P)**2/P+4-8*cc*x
def loc(g): return -P*diff(g,x)+2*x*g-P*g**2+V(c)          # g=(ln f)'
g1=(m+2)/(2*(1+x))-(m-2)/(2*(1-x))+kap;eta=kap-c
E2=m*(m+1)-6*c+2*eta*(m-1)-(1-x)*(2*kap*(m-1)+4*eta+2*eta*(2*c+eta))+eta*(2*c+eta)*(1-x)**2
rFirst=cancel(together(loc(g1)-E2))
print('local energy identity residual:',rFirst)
g2=-(m-2)/(2*(1-x))-(m+2)/(2*(1+x))+c
rSecond=cancel(together(loc(g2)-(2-6*c*x)))
print('zero mode identity residual:',rSecond)
assert rFirst==rSecond==0
