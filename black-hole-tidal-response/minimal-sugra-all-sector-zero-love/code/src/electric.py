"""Reuse only the generic tensor machinery from tensor.py on different metric jets."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
from pathlib import Path
src=Path('tensor.py').read_text()
exec(src[:src.index('h[0,4]')])
# U0=difference, V0=sum of the two log radii
U0,V0,H0,A0,B0=[S.Function(t)(r) for t in ('u0','v0','h0','a0','b0')]
h[0,0]=g[0]*(V0+U0)*Y
h[1,1]=g[1]*(V0-U0)*Y
h[2,2]=-2*g[2]*V0*Y
for i in [3,4]:h[i,i]=g[i]*2*(H0-V0)*Y
h[0,1]=h[1,0]=B0*Y
A=[0,0,0,0,A0*U*J]
exec(src[src.index('def d('):src.index('assert (inv*h)')])
trace=(inv*h).trace()/2
exec(src[src.index('@memo'):src.index('def ein(')])
eq=[]
for i in I:
    for j in range(i,5):
        e=red(R(i,j,1)-stress[1][i,j])
        if e!=0:eq.append((str(i)+str(j),e))
ff=inv*a*inv+di*B*inv+inv*B*di+trace*inv*B*inv
for i in I:
    e=red(sum(d(r*r*ff[j,i],j) for j in I))
    if e!=0:eq.append(('A'+str(i),e))
print('nontrivial components',[i for i,e in eq],flush=True)
alpha=(b-s)/2
P,Q=S.symbols('P Q')
def diff(f):return S.cancel(f.diff(r)+f.diff(P)*Q+f.diff(Q)*(L*P-(2*r-b-s)*Q)/H)
C=((s+b)*r-2*b*s)/(2*alpha*r)
T=L*P-(2*r-b-s)*Q
k=2*alpha/(L-2)*(diff(T)+(2*r-b-s)*T/H)
# normal frame, curved normal scaled by sqrt(3)*p, tangent, off-diagonal
modes=[(-3*P,-C*P,0,-p*H*P/(alpha*r*r),0),
       (0,2*(3*b*s/4)*H*Q/(alpha*r),0,3*p*C*H*Q/(2*r),0),
       (T,-C*T,k,-p*H*T/(alpha*r*r),0),
       (0,0,0,0,G*(r-s)*Q)]
for i,(u0,v0,h0,chi,hty) in enumerate(modes):
    chi=S.sympify(chi)
    af=S.cancel((r*r*diff(chi)+2*p*(h0-v0))/L)
    assert red(diff(af)-r*r*chi/H)==0
    assert red((S.sympify(3*v0-u0)).subs(r,b).subs(Q,L*P/(b-s)))==0
    vals={}
    for f,m in zip([U0,V0,H0,A0,B0],[u0,v0,h0,af,hty]):
        m=S.cancel(m)
        assert S.denom(m).subs(r,b)!=0
        for j in range(3):
            vals[S.diff(f,r,j)]=m
            if j<2:m=diff(m)
    for name,e in eq:
        err=red(e.xreplace(vals))
        assert err==0,(i,name,err)
    print('mode',i,'all 15 + 5, dual, cap PASS. potential',S.factor(af),flush=True)
