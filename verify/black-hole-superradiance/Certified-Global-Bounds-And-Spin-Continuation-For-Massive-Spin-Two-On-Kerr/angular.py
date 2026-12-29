if not __debug__:
    raise SystemExit("Unoptimized Python required")
"""Static Euclidean form, rebuilt as norms of separate angular blocks."""
import sympy as s
a,b,c,d,e,x,z,r=s.symbols('a b c d e x z r',positive=True)
f=x/(1+x)
F=1-2/r
def shift(P):
    return s.factor((-(r*r*F*P.diff(r)).diff(r)/P).subs(r,2*(1+x)))
for dipole in [True,False]:
    L=2 if dipole else z+6
    es=0 if dipole else e
    dsq=f*L*d*d
    esq=2*L*(L-2)*es**2
    # In the scaled variables the mixed block splits into trace and STF.
    tt=L*a**2
    rr=L*(b-2*f*d)**2
    mixed=f*((2*(b-c)-L*d)**2+L*(L-2)*(d+2*es)**2)
    sphere=2*L*c*c+(L-4)*esq+6*f*dsq+4*f*L*d*(c+(L-2)*es)
    time=(1-f)**2/(2*f)*((a-b)**2+dsq)
    # sectional curvatures in units r^-3, polarize -2 R_ikjl h_ij h_kl
    h=s.diag(a,b,c,c)
    K=s.Matrix([[0,2,-1,-1],[2,0,-1,-1],[-1,-1,0,2],[-1,-1,2,0]])
    h[1,2]=h[2,1]=s.sqrt(dsq)
    h[2,3]=h[3,2]=s.sqrt(esq/2)
    pot=-(1-f)*sum(K[i,j]*(h[i,i]*h[j,j]-h[i,j]**2) for i in range(4) for j in range(4))
    P=r**(-2 if dipole else -1)
    radial=shift(P)*(a*a+b*b+2*c*c+esq)+shift(P*s.sqrt(F) if dipole else P)*2*dsq
    fields=[a,b,c,d] if dipole else [a,b,c,d,e]
    B=(s.hessian(tt+rr+mixed+sphere+time+pot+radial,fields)/2).applyfunc(s.factor)
    if dipole:assert (B*s.Matrix([1,1,-1,1])).applyfunc(s.factor).is_zero_matrix
    for i in range(1,4 if dipole else 6):
        D=s.factor(B[:i,:i].det(method='domain-ge'))
        for p in D.as_numer_denom():
            assert min(s.Poly(p,x,z).coeffs())>0 and p.subs(z,0)!=0
        print('dipole' if dipole else 'L>=6',i,'z=0:',s.factor(D.subs(z,0)))
print('PASS nonnegative dipole, positive L>=6 incl. z=0. Odd restrictions inherit the signs.')
