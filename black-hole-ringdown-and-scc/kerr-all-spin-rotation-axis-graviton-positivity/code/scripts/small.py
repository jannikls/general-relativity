"""Alternative compactification test for the signed tail. No project imports.
Set R=x on left, R=max(4,x') on right, v=1/R, k=kappa*R.
S=v^2 or k^4 v^2. Compute S v f, S f' and g0/v^2.
Use the diagonal norm of grad b and bisect boxes that fail a 0.18 test.
"""
import sys
from flint import arb as A, acb as C, ctx
from fractions import Fraction as Q
ctx.prec=int(sys.argv[1])
def rat(q):return A(q.numerator)/q.denominator
def interval(p):return rat(p[0]).union(rat(p[1]))
eta=rat(Q(109,1000))**2
def bound(mode,par):
    h,v,k,y,p,t=map(interval,par)
    right=mode!=0
    S=v*v*(k**4 if right else 1)
    def data(H):
        W=C(y,(-1 if right else 1)*v*H)
        phase=k*W
        D=W*(2*phase).sinc()
        if right:
            c=phase.cos()**2/2
            a=(k*v)**2
            val=(c*(c+p*a)+t*a*a)/D
            der=k*k*(2*c+p*a)+(2*phase).cos()*val/D
        else:
            c=(W*phase.sinc())**2/2
            val=(c*(c+p*v*v)+t*v**4)/D
            der=2*c+p*v*v-(2*phase).cos()*val/D
        return val,der,D
    f,j,D=data(h)
    if mode==2:
        g=(f.imag/v).lower()
    else:
        # vertical average along the full segment with two subintervals
        g=(h*sum(data(h*A(i,A(1)/2)/2)[1].real.lower() for i in [A(1)/2,A(3)/2])/2).lower()
    if not g>0:return None
    small=(S/g).upper()
    if not right and abs(f)>0:small=min(small,(S*v/abs(f)).upper())
    l=small*small
    if not l<rat(Q(1,8)):return None
    # m^2=1/M^2 <= eta. Separate signed terms so the same test includes m=0.
    z=9*k*k-15/(4*D*D)
    loss=eta*(v*v*max(A(0),-z.real.lower())+v*abs(f.real)*abs(z.imag)/g)
    grad=(1+2*l)**2/(1-2*l)
    quad=(S*(2+v*v*eta*abs(z)))**2+eta*(16+grad)*abs(j)**2
    return (1-loss-quad/(4*g*g)).lower()
def run(mode):
    # cover a larger end chart, k<=.38. R=4 on the cap.
    z=Q(0)
    box=[(Q(1,2),Q(3,2)),(z,Q(1,4)),(z,Q(6,5) if not mode else Q(38,100)),(Q(1),Q(1)),(z,Q(33,10)),(Q(-11,25),Q(11,25))]
    if mode==2:box[1:4]=[(Q(1,4),Q(1,4)),(z,Q(44,1000)),(z,Q(1))]
    priorities=([10,12,48,0,3,2],[9,9,12,0,1,1],[9,0,2,20,1,1])[mode]
    work=[(box,0)]
    accepted=empty=0;worst=A(1);height=0
    while work:
        B,d=work.pop()
        if B[1][0]*B[2][0]>Q(11,1000):
            empty+=1;continue
        r=bound(mode,B)
        if r is not None and r>rat(Q(9,50)):
            accepted+=1;worst=min(worst,r);height=max(height,d);continue
        if d>36:raise ArithmeticError((mode,B,r))
        i=max(range(6),key=lambda i:priorities[i]*float((B[i][1]-B[i][0])/(box[i][1]-box[i][0])) if priorities[i] else 0)
        a,b=B[i];u=(a+b)/2
        for sl in [(a,u),(u,b)]:work.append((B[:i]+[sl]+B[i+1:],d+1))
    print(ctx.prec,'chart',mode,'accepted',accepted,'outside',empty,'depth',height,'min',worst.str(14),flush=True)
for k in range(3):run(k)
print('PASS independent tail through 11/1000')
