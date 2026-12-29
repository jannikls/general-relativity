"""Exact rational substitutions from horizon residues through the scaled current bounds."""
import sympy as sp

if not __debug__: raise RuntimeError('Assertions required')
def eq(name,p,q):
    num,_=sp.together(p-q).as_numer_denom()
    assert sp.expand(num)==0,name
    print(name,'OK',flush=True)

x,s,t,H,h=sp.symbols('x s t H h')
c=1/s
d=1+x+c
N=(c+d)*(1-x)
Z=(1+d)*(c-x)/N
o=1+(Z-1)*t
ds=1+(1+x)*s
ns=ds+1
d1,dx=ds+s,ds+x*s
D,b=1-x*s,1+x*s
ec=1-x
E,S,T=ec/H,s/H,t/H
O=s*E*ns+dx*(1-s)*T
ell=ds+(2*h-x)*s**2
k=(1-t)*(E*(1-s)+2*(1+h)*S)/(1+x)+T*ell/b
v=t*s/(ns*b)+(1-t)/(d1*(1+x))
u=T*D/b+(1-t)*E/(1+x)
eq('s^2 N',s**2*N,s*ec*ns)
eq('j',s**2*N*Z,d1*D)
eq('HO',s**2*N*o,H*O)
eq('1/delta',1/(Z-1),s*ec*ns/(dx*(1-s)))
eq('scaled width',dx*(1-s),d1*D-s*ec*ns)
# Divide omega by a X m, and residues by a X m W. Use all four roots in each derivative.
Om=2*S/k*((1-t)/(1+x)+t*s/b)
Q=2*s**2/(H*k*ec*ns)
def res(r):
    return -((r**2+h)*Om-1)/sp.prod(r-z for z in [x,1,c,-d] if z!=r)
eq('e/(a X W)',res(x),s**2*u/(k*ec*D))
eq('f/(a X W)',res(-d),s**2*v/(H*k))
eq('Za0/(a X W)',Z*(res(1)+res(x)),(1-t)*Q)
eq('b0/(a X W)',res(c)+res(x),t*Q)
# Replace a w X/k by R, W s^2 by w, and L/m^2 by L*.
# Use the scale identities above so we can treat remaining factors as indeterminates.
R,w,L,lam=sp.symbols('R w Lstar lambda')
D,ec,ns,v,u,d1,O=sp.symbols('D ec ns v u d1 O')
mass=s*ec*ns
Z=d1*D/mass
o=H*O/mass
f=R*v/H
e=R*u/(ec*D)
C=S*ns*R**2*v*u
Q=2*R/(H*ec*ns)
a0=(1-t)*Q/Z
Um=4*Z*e*f
def Vm(y):return Um/y+w*L/mass+(Z+1-3*y)*lam**2
eq('scaled left',mass*(Vm(o)-Um/(2*o)-2*Z*lam**2),w*L+2*d1*C/(H*O)-(d1*D-mass+3*H*O)*lam**2)
eq('scaled right',mass*Vm(Z),w*L+4*C/D-(2*d1*D-s*ec*ns)*lam**2)
eq('gamma',Um/Q**2,d1*ns*v*u/S)
eq('bmin per negative scaled right',1/(2*a0*Q*mass),d1*D/(8*R**2*S**2*(1-t)))
print('PASS')
