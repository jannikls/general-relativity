"""Coefficientwise checks in Z[parameters,r,u] using FLINT. No interpolation."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
from flint import fmpz_mpoly_ctx
from itertools import combinations
from math import prod
def variables(names):
    return fmpz_mpoly_ctx.get(tuple(names.split()), 'lex').gens()
def check(label,left,right):
    assert left == right, (label, str(left-right)[:400])
    print("identity",label,"PASS",len(left),"terms on each expanded side")
def elementary(xs,k):
    return sum(map(prod,combinations(xs,k)))
def running():
    print("KTB, three independent self-dual flux parameters")
    h,R,a,b,c,r,u=variables("h R a b c r u")
    m=R-1
    N=m+h
    d=N**2-m**2
    G=r*r-u*u+d
    l=a*b*c
    S=a+b+c
    H=a*b+b*c+c*a
    # g=gamma=g0/(4R), F=(4R)^2(1-gamma^2)
    g0=l*(2-h)-2*R*S
    F=16*R**2-g0**2
    # k_i=v_i/sqrt(F) up to common reflection
    v=[g0+4*R*i for i in [a,b,c]]+[4*l-3*g0-4*R*S]
    e1,e2,e3,e4=[elementary(v,i) for i in range(1,5)]
    check("signed current",e1,4*l)
    # M=M0/F and D=D0/F
    M0=4*R**2*(2*m+h*H)+2*g0*R*h*S+h*g0**2
    D0=4*R**2*(-2*N+h*H)+2*g0*R*h*l
    check("mass",e3,e1*(F+2*M0))
    check("dipole",4*(D0**2-M0**2),d*(e4-e2*F+F**2)-4*d**2*l**2*F)
    X,Y=r+m-N-u,r+m+N+u
    # mu0=4R X Xi mu
    mu0=g0*X**2*(Y-2*N)-4*R*X*h*S*(r+m)+2*R*l*h*((-h-2*u)*X-2*h*Y)
    W0=16*R**2*Y*G*(X+h*a*b)*(X+h*b*c)*(X+h*c*a)-mu0**2
    L=d*(e2-2*F)+4*d**2*l**2
    check("full W^2",W0,X**2*(G*(F*G+4*M0*r+4*D0*u+L)-4*d**2*l**2*(r-1)**2))
    check("twist", (g0*X-4*R*l*h)*G-mu0, -2*d*l*X*(r-1))
def star():
    print("HPS, s=q^2, u=N*v, b2=N^2, r+-=m+-1")
    m,d,s,r,v=variables("m d s r v")
    b2=m*m+d
    G=r*r-b2*v*v+d
    U,V=m+1,m-1
    L=U+s**3*V
    B=U**2-s**3*V**2
    W=L**2-4*s**3*b2
    e=-4*d
    check("radicand",W,(U-s**3*V)**2-4*s**3*(1+d))
    # F1=G+f/((1-s)*B*L^2); Z=G+z/((1-s)^2*L^2)
    H=U**2-s**2*V**2
    K=U**2-s**4*V**2
    A=m*H*L**2+4*s**2*b2*((1-s)*U*V*L-m*K)
    f=s*(2*A*(r-m*v)-2*d*((H*v-(U**2+s**2*V**2))*L**2+
               4*s**2*b2*(U**2+s**4*V**2-K*v)))
    z=(1-s**2)*W*(2*m*(r-m*v)-2*d*v)-2*d*W*(1+s**2)
    y=2*(1-s**2)*B*(r-m*v)+s**2*e*(U-s*V-(U+s*V)*v)
    # k_i=sign * sqrt(s W/F) v_i; e1^2=64*s^3*W/F
    F=(1-s)**3*B*L**2
    a=2*s-U+s**2*V
    vs=[a,a,a,8*s-3*a]
    e1,e2,e3,e4=[elementary(vs,i) for i in range(1,5)]
    M4=2*(1-s)**2*(s*A+B*(1+s)*W*m)
    D4=(1-s)**2*(-2*s*m*A-2*d*s*(H*L**2-4*s**2*b2*K)
                 -2*B*(1+s)*W*b2) # 4ND F
    check("current",e1,8*s)
    check("mass",2*e3*s*W,e1*(2*F+M4))
    j2=4*d**2*s**3*W # j^2 F
    check("dipole",D4**2-b2*M4**2,4*b2*d*(e4*(s*W)**2-e2*s*W*F+F**2)-16*b2*j2*F)
    W0=(G*(1-s)*B*L**2+f)*(G*(1-s)**2*L**2+z)-s*W*b2*y**2
    T=d*(e2*s*W-2*F)+4*j2
    check("full W^2",W0,L**2*(G*(G*F+M4*r+D4*v+T)-4*j2*(r-1)**2))
if __name__=='__main__':
    running()
    star()
