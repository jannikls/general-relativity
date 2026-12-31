"""An exact alternative to interval pivots. Ascending scaled Jacobi bases.
Compute polynomial principal minors by fraction-free elimination. Map
d = (a + b*t)/(1+t) on each dyadic [a,b] and check power coefficients."""
from math import comb
from flint import fmpq as Q, fmpq_poly as Poly
d=Poly([0,1])
den=16-d**2
def check(test, why):
    if not test: raise ArithmeticError(why)
def prove(p,a=Q(0),b=Q(1),depth=0):
    # Bernstein coefficients from the exact Taylor coefficients about a.
    n=p.degree()
    check(n>=0 and depth<16,'unresolved polynomial')
    local=p(Poly([a,b-a]))
    if all(sum(local[k]*Q(comb(i,k),comb(n,k)) for k in range(i+1))>0 for i in range(n+1)):
        return 1,depth
    mid=(a+b)/2
    l,u=prove(p,a,mid,depth+1)
    r,v=prove(p,mid,b,depth+1)
    return l+r,max(u,v)
def pencils(m,offset):
    start=max(1,abs(m))
    levels=[(l,s) for l in range(start,8) for s in (1,2) if l>=s]
    # Squared component 1 scale. Component 2 has additional factor K_l.
    scale={start:Q(1)}
    for j in range(start+1,8):
        scale[j]=scale[j-1]*Q((j*j-1)*(j*j-m*m),j*j*(4*j*j-1))
    def K(l): return l*(l+1)-2
    def norm(l,s): return scale[l]*(1 if s==1 else K(l))
    def cos(l,h,s):
        l,h=sorted((l,h))
        if l<s or h-l>1: return Q(0)
        if l==h: return norm(l,s)*Q(-s*m,l*(l+1))
        return scale[h]*(1 if s==1 else (l-1)*(l+3))
    def entry(a,b):
        l,s=a
        j,t=b
        if s!=t:
            if s==1: l,j=j,l
            mixed=cos(l,j,2)-K(l)*cos(l,j,1)
            return d*(8+d**2)*mixed-(4*d*den*norm(l,2) if j==l else 0)
        diag=Poly([])
        if j==l:
            diag=4*K(j)+Poly([offset])+(4*d**2-16 if s==2 else 0)
            if j==7: diag-=Q(4,58)
            diag*=den*norm(j,s)
        return diag+cos(l,j,s)*(3*den+(3-2*s)*(7*d**2-16))
    mat=[[entry(i,j) for j in levels] for i in levels]
    check(mat==list(map(list,zip(*mat))),'asymmetry')
    previous=Poly([1])
    cert=[]
    while mat:
        pivot=mat[0][0]
        cert.append((pivot.degree(),*prove(pivot)))
        def minor(i,j):
            val,rem=divmod(pivot*mat[i][j]-mat[i][0]*mat[0][j],previous)
            check(not rem,'inexact polynomial division')
            return val
        tail=range(1,len(mat))
        mat=[[minor(i,j) for j in tail] for i in tail]
        previous=pivot
    print(m,'degrees, positive pieces, max depth',cert)
    return len(cert)
print('Independent exact polynomial proof of all five Schur-corrected pencils')
print('positive minors',sum(pencils(m,t) for m,t in [(0,1),(1,Q(3,2)),(-1,Q(-3,4)),(2,3),(-2,Q(-11,5))]))
