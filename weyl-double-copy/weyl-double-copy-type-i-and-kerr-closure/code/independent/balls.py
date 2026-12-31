"""Fresh complex matrices at each precision, exact comparisons for all entries."""
from flint import ctx,acb,acb_mat,fmpq,fmpq_mat
from sympy import QQ_I
from pathlib import Path
for bits in (256,512):
 ctx.prec=bits
 def exact(s):
    l=s.split('/')
    return fmpq(int(l[0]),int(l[1]) if len(l)==2 else 1)
 b=list(map(exact,Path('balls.dat').read_text().split()))
 assert len(b)==758
 A=fmpq_mat(25,25,b[2:627]);R=fmpq_mat(25,5,b[628:753])
 S=A.solve(R)
 assert A.det()==b[627]
 assert S[6,1]-S[1,2]+sum(b[753+i]*S[5*i+1,0] for i in range(4))==b[757]
 def mat(M):return acb_mat(M.nrows(),M.ncols(),[acb(x) for x in M.entries()])
 B=mat(A);H=B.inv()*mat(R)
 assert all(u.contains(x) and u.is_finite() for u,x in zip(H.entries(),S.entries()))
 val=H[6,1]-H[1,2]+sum(acb(b[753+i])*H[5*i+1,0] for i in range(4))
 vals=[(B.det(),b[627]),(val,b[757])]
 for line in Path('rank.dat').read_text().splitlines():
    arg,*entries=map(exact,line.split())
    M=fmpq_mat(20,20,entries)
    assert M.det()==arg**3*(1+arg)**3
    vals.append((mat(M).det(),M.det()))
 for v,ref in vals:assert v.contains(ref) and v.is_finite() and not v.contains(0)
 print(bits,'125 solve enclosures, determinants and defect rel bits',[v.rel_accuracy_bits() for v,ref in vals])
 def checks(x,q):
    j=1+x*q; F=(1-x)*(1-3*x)*q
    a=(1-x)/2
    k=(x+1)/(x-1)
    t=((x-1)*q-x-1)/12
    c=((x+1)*(x*x+14*x+1)-48*(x*x-10*x+1)*t-720*(x+1)*t*t)/(18*(x-1)**4)
    dk=(k*k-1)*(k-q)/2
    dq=(27*k**3-63*k*k*q+42*k*q*q-27*k-10*q**3+27*q)/18
    dt=((dq-dk)/6-t*dk)/(k-1)
    y,z=2*c-q,2*c+q
    disc=6*q*F-2*((3*x-2)*q)**2
    return [F+4*a*(3*x-2)*q+12*a*a*q,disc+2*q*q,c+(k-1)*(9*k**3-18*k*k*q+5*k*q*q-9*k+12*q)/36,
     (x+1)**3+54*(x-1)**2*(dt-t)-(1080*x+432)*t**2+4320*t**3,
     (2*x*q+1)**2-4*x*q*j-1,(1-x)**2-(1+x)**2+4*x,
     16*x*z-(2*x+2*z-y)**2+y*y-4*y*(x+z)+4*(x-z)**2],[disc,c,x**3*(1+x)**3]
 acc=[]
 for i in range(1,129):
    zs,ns=checks(acb(i,1)/acb(3*i,-1),acb(i,7)/(i+9))
    assert all(t.is_finite() and t.contains(0) for t in zs)
    assert all(t.is_finite() and not t.contains(0) for t in ns)
    acc.extend(t.rel_accuracy_bits() for t in ns)
    # exact Gaussian rational controls
    u,v=checks(QQ_I(i,1)/QQ_I(3*i,-1),QQ_I(i,7)/QQ_I(i+9))
    assert not any(u) and all(v)
 print(bits,'7*128+5=901, 3*128+5=389, independent controls min rel bits',min(acc))
