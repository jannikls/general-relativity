"""Direct Maxwell elimination and rho integration. All identities over Q."""
import sympy as m
def check(name,a,b=0):
    v=m.factor(a-b)
    assert v==0,(name,v)
    print('PASS',name)
r,O,W,h,s,A,B,L,H,U,Y,v,e,P,Q,R,T,k,u,j,X=m.symbols('r O W h s Ds Dh DW dH dW y v e P Q R T k u j X')
c=s/r+2*h/3+W*r
b=Y/r**2+(A+s*h)/r+W*s+(B+h*h)/3+r*(W*h+L/3)+W**2*r**2
p=lambda f:r*r*m.diff(f,r)
E=lambda f:r*(A*m.diff(f,s)+B*m.diff(f,h)+L*m.diff(f,W))+W*r**3*m.diff(f,r)
EX=r*(h+3*W*r)
check('Bianchi p Psi3',p(c)+r*c,2*EX/3)
check('Bianchi p Psi4',p(b)+2*r*b,E(c)+EX*c)
x0,d0=m.symbols('x0 d0')
mx=x0/r+d0+W*r
check('Maxwell p ratio',p(mx)+r*mx,r*(d0+2*r*W))
G=m.expand(r**2*(b-c*c))
match=m.expand(G+(e+v*r)**2)
print('split A matching coefficients', [m.factor(match.coeff(r,i)) for i in range(4)])
check('all matching',match.subs({Y:s**2-e**2,A:s*h/3-2*v*e,B:h*h/3+3*W*s-3*v**2,L:W*h}))
# [d,D]s, [d,D]h and [d,D]W differences, evaluating uneliminated derivatives
Ds=h*s/3-2*v*e
Dh=h*h/3+3*W*s-3*v*v
dh=3*O*u/2+3*(T-R)
dW=P-Q+2*O*T
Ts=s*u/2-2*e*j
DR=-O*k-3*P*s/2
Du=m.expand(dh*s/3+h*u/3-2*O*j*e-2*v*j-O*Ts+(R+T)*s)
Th=3*Du/2-3*k
TW=X-DR-k*O
C2=2*h*dh/3+3*dW*s+3*W*u-6*v*O*j-(3*(W*u+O*Du)/2+3*(X-DR))-O*Th+2*R*h
C1=dW*h+W*dh-(P*h+2*W*T+2*O*X)-O*TW+(3*R-T)*W
check('S3',C2,3*W*u/2+2*h*T-3*P*s/2-3*Q*s-3*X)
check('key elimination',C1-O*C2,Q*(3*O*s-h))
check('v branches',(3*W*s+3*O*Ds-Dh).subs(h,3*O*s),3*v*(v-2*O*e))
check('time derivative',3*(T-R)*s+3*O*Ts-Th.subs(h,3*O*s),3*(k-R*s-j*(2*O*e-v)))
check('Ricci',DR*s+R*Ds+3*P*(s*s-e*e)/2+(O*k-O*R*s)*s,
    R*(h-3*O*s)*s/3-2*R*v*e-3*P*e*e/2)
# B: normalized Maxwell residuals, chi derivatives logarithmic
f,g,l,n,dc,db,Pc,PX,M,N=m.symbols('f g l n dc db Pc PX M N')
r0=p(c)+c*(r+f)-2*(EX+g)
r1=p(b)+b*(2*r+f)-2*(E(c)+c*(EX+g))
check('E log chi',r0,c*f-2*(g+2*W*r*r+2*h*r/3))
check('p log chi',r1-c*r0,(b-c*c)*f-p(G)/r**2)
r2=dc+c*l-2*(PX+n-M)
r3=db+b*l-2*(Pc+c*(PX+n-2*M))-4*N
check('eth log chi',(r3-c*r2-(b-c*c)*l+db-2*c*dc).subs({db:Pc+c*(PX-4*M)+2*N,dc:2*(PX-3*M)/3}))
check('thorn-prime equation',(-r2/2).subs(PX,3*M+3*dc/2),n+dc+2*M-c*l/2)
rb=r/(1+O*r)
mm=rb*R-(r*r+r*rb)*P/2
mb=r*T-(rb**2+rb*r)*Q/2
Tr=r*mb-r**3*P+r*(P*r*r+Q*rb*rb)/2
check('Held radial',Tr,r**2*(T-r*P/2-rb*Q/2))
for degree in range(4):
    # unit leading coefficient, independent angular/time derivatives
    G0=r**degree
    angular=(1+2*h/3)*r*G0+W*r**3*m.diff(G0,r)-c*p(G0)/2+2*W*r*r*G0
    check('angular '+str(degree),m.expand(angular).coeff(r,degree+2),(4+degree)*W/2)
    if degree==3:continue
    ep=m.cancel((G0-P*r*r*G0+Tr*m.diff(G0,r)+2*mm*G0)/rb+(u/r+2*H/3)*G0-c.subs(W,0)*G0/2)
    check('twist '+str(degree),m.expand(ep).coeff(r,degree+2),-(4+degree)*O*P/2)
    check('real '+str(degree),m.expand(ep.subs({O:0,Q:P})).coeff(r,degree+1),-(3+degree)*P)

