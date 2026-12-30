"""Small exact checks for the separated radial formulas. No floating-point path."""
from fractions import Fraction as Q
from bach import Poly, N, one, shift

def check():
    y,u,d,e2,f,fp,fpp,fppp,C,U,V,a,s = (Poly({shift(one,j,1):Q(1)}) for j in range(N))
    def diff(p):
        return p.D(1)
    delta=y*y-e2
    A=d*(d+2)+6*u*e2-4*u*d*y+2*u*(2*u-2-d)*y*y+4*u*u*y*y*y+u*u*y*y*y*y
    V0=6+d-2*u*y-u*y*y
    # Residual A G - delta A' f' - (4 y A' - delta A'') f.
    # After the derivative, insert G = delta f'' + 6 y f' + V0 f.
    Ap=diff(A)
    App=diff(Ap)
    slope=Ap*(delta*fpp+6*y*fp+V0*f)+A*4*u*(1+y)*f
    other=(diff(delta*Ap)*fp+delta*Ap*fpp+
           diff(4*y*Ap-delta*App)*f+(4*y*Ap-delta*App)*fp)
    if slope-other:
        raise ArithmeticError('radial first integral')
    # Third order polynomial at e=0 and the terms shifted by 1, 2 and -2.
    lhs=delta*fppp+8*y*fpp+(6+V0)*fp+diff(V0)*f-4*u*(1+y)*f

    def monomial(j):
        return Q(1) if j==0 else monomial(j-1)*y
    # Substitute formal f=y^s, multiply by y^(3-s).
    Y=Poly()
    for k,v in lhs.items():
        deg=sum(k[4:8])
        if deg!=1: raise ArithmeticError('linearity')
        j=k[4:8].index(1)
        w=Poly({shift(k,4+j,-1):v})*monomial(3-j)
        for t in range(j): w=w*(s-t)
        Y+=w
    ref=(s*(s*s+5*s+6+d)*y*y-2*u*(s+3)*y*y*y
         -u*(s+6)*y*y*y*y-e2*s*(s-1)*(s-2))
    if Y-ref: raise ArithmeticError('radial recurrence')
    # Inner equation, (x^2-1)f''=-6xf'-Cf. Work in a polynomial
    # representation multiplied by x^2-1 to clear the denominator.
    D=y*y-1
    def apply(P,Q1):
        # z=P f+D Q1 f'.
        b=diff(P)-C*Q1
        c=P+diff(D*Q1)-6*y*Q1
        # z'=b f+c f'
        return (D*diff(b)-C*c+6*y*b+C*P, D*(b+diff(c))+C*D*Q1)
    g,h=apply(U*(y-1),V)
    if g-y*(6*U-2*C*V) or h-D*(2*U-4*V): raise ArithmeticError('inner derivative')
    print('Radial first integral, resonant recurrence and inner commutator passed')

if __name__=='__main__': check()
