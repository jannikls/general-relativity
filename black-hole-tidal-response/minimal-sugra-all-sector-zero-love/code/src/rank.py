"""Rank lower bound from exact evaluation of 32 columns of the Laurent ansatz.
One specialization suffices to bound the generic nullity from above.
"""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from flint import fmpq as Q,fmpq_mat
def column(field,k,q,r,L,c):
    # r,s,b = r,1,2
    D=(r-1)*(r-2)
    a=2*r-3
    for P,J in ((1,0),(0,1)):
        K=(L*P-a*J)/D
        T=((L-2)*J-2*a*K)/D
        x,y,z=[P,J,K,T][q:q+3]
        f=r**k*x
        g=k*r**(k-1)*x+r**k*y
        h=k*(k-1)*r**(k-2)*x+2*k*r**(k-1)*y+r**k*z
        u=[0,0,0,0]
        if field in (0,2):
            s,b=[(1,2),(2,1)][field//2]
            u[field]=-r*r*D*h-b*r*(r-s)*g+(6+L*r*r-2*r*s)*f
            u[field+1]=(Q(3,2) if field==0 else -1)*L*f/r
        elif field==1:
            u=[4*r**2*f,(r-1)*(-r*(r-2)*h+(2-2*r)*g)+L*r*f,0,-4*c*(r-2)*g/3]
        else:
            u=[0,6*c*(r-1)*g,6*r*r*f,(r-2)*(r*(r-1)*h+(2*r-1)*g)-L*r*f]
        yield from u
for L in [Q(6),Q(7,3)]:
    for c in [Q(0),Q(1,2),Q(1)]:
        mat=fmpq_mat([[z for r in range(3,15) for z in column(j,k,q,Q(r),L,c)]
          for j in range(4) for q in (0,1) for k in range(-2,2-j%2+q)])
        n=mat.nrows()-mat.rank()
        print('L',L,'lambda',c,'columns',mat.nrows(),'nullity at most',n)
        assert n==(4 if c==1 else 0)
