"""Weight-zero reduction. d=eth/t, D=eth'/bar(t)."""
import sympy as s
x,y,a,b,h,g,z,l=s.symbols('x y a b h g z l')
J=2+x-a*(2+y)
jc=J.xreplace({x:y,y:x,a:b})
V=(x,y,a,b,h,g,z)
dV=(x*(1-y),y*(3*b-2-y),1+x-a*(1+y),b*b+g-b,J-2*(1+y)*h,(3*b-l-2)*g,5+11*x-z*(1+y))
DV=(x*(3*a-2-x),y*(1-x),a*a+h-a,1+y-b*(1+x),(3*a-z-2)*h,jc-2*(1+x)*g,s.Symbol('Z'))
def diff(F,vals=dV):
    return s.factor(sum(s.diff(F,k)*v for k,v in zip(V,vals)))
D=lambda F:diff(F,DV)
# [p,P] on a weighted quantity divided by t*bar(t), after evaluating t=bar(t)=1
def com(F,e,E,p,q):
    return (1-a)*e+(1-b)*E-(p*(x-a)+q*(y-b))*F
m1=1-a*b
M1=m1-com(1,5,z,6,0)
k2=J+2*(1-b)*h
# p^2 P S from commuting twice (pS=c)
S2=com(h,J-b*h,(2*a-z)*h,-3,1)+com(h,J,(3*a-z)*h,-2,2)
E1=s.factor(diff((3*a-z)*h)+3*(1+y)*(3*a-z)*h-(D(J)+(3+x)*J)+2*(x+y)*h)
E2=s.factor(-S2+2*h*M1+(a-1)*k2+2*(x-1)*h)
E3=s.factor(S2-D(k2)-(3+x)*k2+2*a*k2-4*m1*h+(a+1)*k2-3*h*x)
def check(label,F):
    F=s.factor(F)
    print(label,F)
    assert F==0
def num(F):return s.factor(s.cancel(F).as_numer_denom()[0])
def sw(F):return F.xreplace({x:y,y:x})
check('p^2 Ricci',E3)
check('PS coefficient',(-2*(1-a)+(1-b)*(a-z)+4*(x-a)-M1)/2-(1-x))
B=3*x+y-4
check('horizontal c',E1-( (2*a-3-z)*J-3*(2*x-y)*h))
check('radial S',E2-3*((a-1)*J+B*h))
A=(2+x)/(2+y)
base={a:A,b:1/A,h:0,g:0}
check('D J at J=0',(D(J)+(2+y)*h).subs(a,A))
# a
u=s.Symbol('u')
K=(a-1)*u**2+(2+x)*u-3*x/2
du=u-u**2
Kd=diff(K)+s.diff(K,u)*du
print('a remaining',s.factor(Kd-(1-y-2*u)*K))
print('a resultant',s.factor(s.resultant(K.subs(a,A),Kd.subs(a,A),u)))
p=4*x**3*y+24*x*x*y-x*y**3-6*x*y*y+36*x*y-8*x+32*y
q=s.Symbol('q')
def unit(*F):
    G=s.groebner(F,q,x,y)
    print('saturated basis',G.exprs)
    assert G.exprs==[1]
unit(p,sw(p),1-q*(x-y))
# b, J nonzero
H=(1-a)/B
Z=2*a-3-3*(2*x-y)*H
N=lambda F:num(F.subs({h:J*H,z:Z}))
F=N(diff(E2)); G=N(diff(Z)-5-11*x+Z*(1+y))
R=s.factor(s.resultant(F,G,b)/(27*y*(a-1)*B))
print('R',R)
assert R.is_polynomial(a,x,y)
W=s.factor(s.resultant(R,N(D(R)),a))
print('eliminant',W)
assert W!=0
print('conjugate gcd',s.factor(s.gcd(W,sw(W))))
W=s.cancel(W/((x-1)*(y-1)))
assert W.is_polynomial(x,y) and s.gcd(W,sw(W)).is_number
# b, c zero
mu=s.Symbol('mu')
L=M1+(a-1)*(mu+2-b)+2*(x-1)-com(1,mu,2*a-z,-3,1)
Ric=M1-2*m1+(a+z)*(mu+2-b)+3*x
print('real L, Ric',s.factor(L.subs(base).subs({x:1,y:1})),s.factor(Ric.subs(base).subs({x:1,y:1})))
print('coefficient mu',s.factor(s.diff(L,mu).subs(base)))
M=s.factor(s.solve(L,mu)[0].subs(base))
print('mu',M)
Aeq=num(Ric.subs(base).subs(mu,M)); print('Ricci',Aeq)
def finite(F):
    print('finite',F)
    G=s.groebner([F,sw(F),1-q*x*y*(x-y)*(x+2)*(y+2)],q,x,y)
    print('basis size',len(G.polys),'tail',s.factor(G.exprs[-1]))
    assert G.is_zero_dimensional or G.exprs==[1]
def zcheck(Z):
    print('z',Z)
    finite(num((diff(Z)+(1+y)*Z-5-11*x).subs(base)))
for fac,_ in s.factor_list(Aeq)[1]:
    if not fac.has(z):finite(fac)
    else:
        print('coefficient z',s.factor(s.diff(fac,z)))
        zcheck(s.factor(s.solve(fac,z)[0]))
U=s.factor((x-1)/(A-1))
zcheck(s.factor((1+x/2)/U-1))
for f,val in [(3/(2*(1+z)),3),(-1-3/(1+z),-8)]:
    Dz=s.factor((val-2*f)/s.diff(f,z))
    print('real Dz',Dz,'comm',s.factor(s.diff(Dz+z,z)*(16-2*z)+4*(Dz+z)-48+2*z))

