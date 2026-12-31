"""Exact consistency checks for the far system and the trapped symbol."""
from sympy import symbols, I, Matrix, diag, cancel, diff, Function, factor
Q,L,r,a,n,t,z=symbols('Q L r a n t z')
x=Q**2; D=1-x; b=2*Q/D; beta=2*x/D; C=3/(2*Q)
S=r**2+a**2; d=r-x; De=S-2*r+x; H=S+beta*De
def verify(name,*xs):
    for y in xs:
        if not (cancel(y)==0):
            raise AssertionError((name,factor(y)))
    print(name,len(xs),'zeros')
P=Matrix([[1,1],[I*Q,I/Q]])
A=Matrix([[0,I*(C-L)],[I*(C+L),-3]])
B=Matrix([[0,b],[b,2*I*(1+beta)]])
T=(P.inv()*A*P).applyfunc(cancel)
print('limiting transport',T)
verify('diagonalization',*(B*P-P*diag(I*beta,I*(2+beta))))
verify('coupling',T[0,0]+3,T[1,1],T[0,1]*T[1,0]-(L**2-C**2),T[0,1].subs(L,-C)+3/x)
f=Function('f')(t)
u=t**n*f
v=t*diff(u,t)+3*u
verify('incoming Kummer reduction',(t*diff(v,t)-2*I*t*v-n*(n+3)*u)/t**n-
       t*(t*diff(f,t,2)+(2*n+4-2*I*t)*diff(f,t)-2*I*(n+3)*f))
nu2=(a*b)**2+S**2/De
verify('dispersion',(b*b*d*d+nu2)*De-H**2)
sk=-2*b*C*d/De+(diff(De,r)*H+diff(H,r)*De)/De**2-H*b*b*d/(De*(b*b*d*d+nu2))
cubic=2*r*De-(r-1)*S
print('skew divided by trapping polynomial',factor(cancel(sk/cubic)))
verify('normal symbol',sk*De**2*H+cubic*(2*S+3*beta*De))

