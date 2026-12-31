"""Exact consistency checks of the reductions, independent of the ball runs."""
from sympy import I, symbols, diff, cancel, expand, Function
x,D,w,a,Q=symbols('x D w a Q',nonzero=True)
h=1+D/2
r=h+x
Del=x*(x+D)
K=w*Del+2*w*r-2*a
W=K**2-4*I*(r-1)*K+Del*(8*I*w*r-Q+2)
alpha=I*w
for mu in (-I*(2*w*h-2*a)/D,2+I*(2*w*h-2*a)/D):
    nu=2-I*(2*w*(2-h)-2*a)/D
    v=mu+nu
    g=alpha+mu/x+nu/(D+x)
    p=2*g*Del-diff(Del,x)
    q=Del*(diff(g,x)+g*g)-diff(Del,x)*g+W/Del
    b0=v*(v-3)+alpha*D*(2*mu-1)+2*w*(2*w*h-2*a)+4*w**2+4*alpha*(h-1)-Q+2
    b1=2*alpha*(v-1)+4*w**2+4*alpha
    assert cancel(p-((2*mu-1)*D+(2*(v-1)+2*alpha*D)*x+2*alpha*x*x))==0
    assert cancel(q-b0-x*b1)==0
    print('Kerr transformed coefficients vanish for',mu)
c,E=symbols('c E')
f=Function('f')(x);S=(1-x)**2*f
op=-diff((1-x**2)*diff(S,x),x)+((2+2*x)**2/(1-x**2)+4+4*c*x-c**2*x**2-E)*S
red=-(1-x**2)*diff(f,x,2)+(4+6*x)*diff(f,x)+(6+4*c*x-c**2*x**2-E)*f
assert cancel(op/(1-x)**2-red)==0
print('ground-state angular equation verified')
k=symbols('k')
P=x*(1-x**2)**2/4
W=k*x*(1-x**2)/2
assert cancel(W**2/P+diff(W,x)-(k*k*x+k*(1-3*x**2)/2))==0
print('Dirac partner identity verified')
