if not __debug__: raise SystemExit("Disable optimized Python before verification")
# kt.py : second-order (scalar-type) constant K_T(s) with 160x160 Gauss points, same quadrature as kq.py ; exactness of K_D-K_T
from kq import *; from ka import cs,cd,dot,K0,A,B
def KT(s,ret=False):
    tot=0
    for sg in (1,-1):
        i=1j*sg; zz=r-i*c; zzb=r+i*c; q=zz*zz*zzb; qr=2*zz*zzb+zz*zz; qc=-2*i*zz*zzb+i*zz*zz; Pn=(c**3*r-c**3+3*i*c*c*r-i*c*c+c*r**3+c-i*r*r-3*i*r); Gt=(c*c-i*c+r*r-3*r)/q; Gp=i*Pn/q
        tr=(2*r-3)/q-Gt*qr/q; tc=(2*c-i)/q-Gt*qc/q; pr=i*(c**3+3*i*c*c+3*c*r*r-2*i*r-3*i)/q-Gp*qr/q; pc=i*(3*c*c*r-3*c*c+6*i*c*r-2*i*c+r**3+1)/q-Gp*qc/q
        e0r=(r*r+1)*tr+pr; e3r=s2*tr+pr; e0c=(r*r+1)*tc+pc; e3c=s2*tc+pc; F2=2*((-e0r**2+D/s2*e3r**2)+(-s2/D*e0c**2+e3c**2))/S**2
        E=-4*s*s/zz**3; Er=12*s*s/zz**4; Ec=-12*s*s*i/zz**4; bE=-4*s*s*6*(c*c-i*c+r*r-3*r)/(S*zz**5); m=1/S; mr=-2*r/S**2; mc=-2*c/S**2; mrr=-2/S**2+8*r*r/S**3; mcc=-2/S**2+8*c*c/S**3; bm=(D*mrr+2*(r-1)*mr+s2*mcc-2*c*mc)/S; gmE=(D*mr*Er+s2*mc*Ec)/S; gmm=(D*mr**2+s2*mc**2)/S
        tot=tot+.5*I((E*E/2+s*s*F2/12+bE/6)*np.log(S)+S*(-E*bm/6-gmE/6)+S*S*E*gmm/12)
    return -2*tot.real/(16*np.pi)
pi=np.pi; der=-dot(cd)/(32*pi); riem=-(8/15)*(A+B)/(16*pi); KD=der+riem+2*B/(16*pi)
if __name__=='__main__':
    print('--- kt.py'); k=[KT(s) for s in (.5,1,1.5,2)]; print('K_T(s)',k); a4=(4*k[0]-k[1])/(1/4-1); a2=k[1]-a4; print('quartic: s^2 %.13f  s^4 %.13f (-1/96=%.13f) check s=3/2 %.1e s=2 %.1e'%(a2,a4,-1/96,a2*2.25+a4*5.0625-k[2],a2*4+a4*16-k[3]))
    print('K_D(1/2) %.14f  K_T(1/2)+2K0 %.14f  diff*384 = %.12f'%(KD,k[0]+2*K0,384*(KD-k[0]-2*K0)))
    print('F LaLb closed? ',F['LaLb'].real,'aabb',F['aabb'].real,'abab',F['abab'].real)
