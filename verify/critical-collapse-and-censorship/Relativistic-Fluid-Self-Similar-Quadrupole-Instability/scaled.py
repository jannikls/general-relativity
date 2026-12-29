import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""GMG evolution rows in regular pressure variables, shared by both solvers."""
def equations(q,s,t,a,h,n,m,l,H,da,dN,K,L,C,M,P,SK,SL,SC,SM,SP):
    g=1+q
    W2=2*h*H-a*a
    Z=1+q*t*W2
    b=s*(1-a)
    w=q*a*t*n-1
    v=l+a*(q*t*n-1)
    mpnd=-2*q*da/g+(l+w)*m-q*a*(q*t*n-1)*t*n+(1-q)*dN
    F=K+q*t*C
    Rt=L+b*K
    Rc=M+b*C
    # S applied to Rf includes S acting on the scalar coefficient b.
    def dd(sp,f,p):return sp+b*p-s*da*f+b*(p+b*f)+v*(p+b*f)
    sc=-2*(2*q*t*n*n+2*h-6*h*H-2*a*(m-a))*F+4*Z*C+3*q*t*m*Rc+4*(m-a)*Rt-(5*q*t*n-2)*M-2*(2*q*t*m*n-2*(m-a)+mpnd)*P
    sk=g*q*t*t*a*Rc+t*(4*a+q*(m+2*a))*Rt-t*(1-q)*M-(t*n+2)*L-(2*t*W2+2*q*t*h-(6*Z+2*q*t*a*(2*m+a)-2*q*t*h))*F-2*t*Z*g*C+2*t*(-m*(1-q)+(q*t*n+1)*a*g)*P
    sp=2*n*F+2*m*P+M
    return [SK-L,-t*dd(SL,K,L)+SL+w*L-2*q*t*a*SP-sk,
                     SC-M,-q*t*dd(SM,C,M)+SM+w*M+2*(m-a)*SP-sc,
                     SP+b*P+sp]

