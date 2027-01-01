if not __debug__: raise SystemExit("Disable optimized Python before verification")
from kq import *
pi=np.pi; cs=dict(zip(names,np.array([3,6,3,2,4,2,2,4,2,.5,2,2,1,2,.5])/360)); cd=dict(zip(names,np.array([12,-96,12,8,16,-52,-52,16,8,2,8,8,-56,8,2])/360))
dot=lambda c:sum(c[k]*F[k] for k in names).real
A=L['lzP'].real; B=L['lzbP'].real      # int ln z Psi2^2 = pi/48, int ln zb Psi2^2 = -pi/96
print('exact?',A*48/pi,B*96/pi)
K0=-(dot(cs)+48/180*(A+B))/(16*pi); print('K0 = %.10f (alternate -0.0006425526)'%K0)
der=-dot(cd)/(32*pi); riem=-(8/15)*(A+B)/(16*pi)
for nm,x in (('same chirality  ln z Psi2^2 + cc',2*A),('cross chirality ln z Psib2^2 + cc',2*B),('chirality-blind (Re Re)',A+B)): print('K_D pair,',nm,'%.10f'%(der+riem+x/(16*pi)))
# alternate second-order constant, pair incl. two scalars
KT={.5:.0080106857,1:.0242302429,2:-.0280790285}
print('K_T pair(1/2) incl 2K0: %.10f'%(KT[.5]+2*K0)); print('1/384=%.10f 1/768=%.10f 1/1536=%.10f'%(1/384,1/768,1/1536))
for nm,x in (('same',2*A),('cross',2*B),('blind',A+B)): d=der+riem+x/(16*pi)-(KT[.5]+2*K0); print('K_D-K_T',nm,'%.10f'%d,'*384 = %.8f'%(d*384))
# pieces of K_T for general s, exact forms?
I_=1j
def KTs(s):
    tot=0
    for sg in (1,-1):
        i=1j*sg; zz=r-i*c; zzb=r+i*c; E=-4*s*s/zz**3; Er=12*s*s/zz**4; Ec=-12*s*s*i/zz**4; m=1/S; mr=-2*r/S**2; mc=-2*c/S**2; mrr=-2/S**2+8*r*r/S**3; mcc=-2/S**2+8*c*c/S**3; bm=(D*mrr+2*(r-1)*mr+s2*mcc-2*c*mc)/S; gmE=(D*mr*Er+s2*mc*Ec)/S; gmm=(D*mr**2+s2*mc**2)/S
        g34=S*(-E*bm/6-gmE/6)+S*S*E*gmm/12; tot=tot+.5*I(g34)
    return -2*tot.real/(16*pi)
for s in (.5,1,2): g=KTs(s); print('s',s,'grad part %.12f  /s^2 = %.12f ; log part %.12f'%(g,g/s**2,KT[s]-g), ' log/(s^2) %.12f'%((KT[s]-g)/s**2))
