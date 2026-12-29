"""Far Whittaker and near hypergeometric coefficients in the critical matching formula."""
import transfer as tr
from angular import *
from transfer import I,params,branches
import platform
def constants(s,m,t,h):
    a=C(1)/2+I*(t-h);b=a+2*I*h;c=1-s-I*(m-t)
    def gam(q):return (q+5).gamma()/q/(q+1)/(q+2)/(q+3)/(q+4)
    def rg(q):return (q+5).rgamma()*q*(q+1)*(q+2)*(q+3)*(q+4)
    def pair(a,b,h):
        near=C(2)**a*gam(c)*gam(b-a)*rg(c-a)*rg(b)
        far=gam(-2*I*h)*rg(C(1)/2-I*h-I*m+s)*(-I*m)**(C(1)/2+I*h-I*m+s)
        return near,far
    return pair(a,b,h),pair(b,a,-h)
def sides(d,D,P):
    (H,O),(L,B)=constants(2,2,P,d)
    (h,o),(k,u)=constants(-2,4,2*P,D)
    return O/H,h*u,k*o
def fixed(p,d):
    # h_- / (P-P0) from the normalized gamma connection
    a=C(1)/2+I*(p-d);b=a+2*I*d;c=-1-I*(2-p)
    h,o=constants(2,2,p,d)[0]
    _,u=constants(2,2,p,d)[1]
    rb=C(2)**b*(c+3).gamma()/c/(c+1)/(c+2)*(a-b).gamma()*(c-b).rgamma()*(1+a).rgamma()*I
    return h*u/(o*rb)
def gapproof():
    par=eig(2,C(1),66,1)[0]
    chi=eig(4,C(2),76,2)
    d=(C(19)/4-par[0]).sqrt()
    check(abs(chi[0][0]-13)<1 and abs(chi[1][0]-25)<1,'angular identification')
    # The third eigenvalue is at least 40-12=28 by min-max.
    r=R('.0005')
    for mode,c in enumerate(chi):
        D=(C(103)/4-c[0]).sqrt()
        v=c[1];t=pad(v[0],c[2])
        norm=sum(abs(x)**2 for x in v).sqrt()+R(0,c[2])
        mix=abs(t)/norm
        low=R(9999);high=R(0); detlo=R(1);dethi=R(0)
        for j in range(12):
            for k in range(12):
                p=pad(d+I/2+r*C(2*j-11,2*k-11)/12,r/12)
                f,h,z=sides(d,D,p)
                amp=fixed(p,d)
                check(abs(f)>R('.10') and abs(f)<R('.22'),'parent',f)
                check(abs(amp)>R('.000003') and abs(amp)<R('.0001'),'detuning',abs(amp))
                de=2*D.real*(abs(z)-abs(h)); up=2*D.real*(abs(z)+abs(h))
                check(de>R(['.09','800'][mode]) and up<R(['.16','1800'][mode]),'denominator',de,up)
                low=min(low,de.lower()); high=max(high,up.upper())
                detlo=min(detlo,abs(amp).lower());dethi=max(dethi,abs(amp).upper())
        check(mix>R('.95') if not mode else mix<R('.28'),'mix')
        print(mode,'denominator',low.str(6),high.str(6),'mix',mix.str(6),'detuning',detlo.str(6),dethi.str(6),flush=True)
def ray():
    for k in range(1024):
        u=R(2*k+1)/2048+R(0,R(1)/2048)
        q=I*u/(1-u+I*u)
        p=pad(C('2.050928966177987925','.5'),R('.00051'))
        K=(1-q)*(2-p)+4*q
        v=K*K+2*I*(1+q)*K-q*(16*I+360-12)-1-q
        check(v.real+q.imag**2/4<R('-.04'),'ray',k,v)
    print('near-ray margin > 0.04 at E=360')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=300
    gapproof()
    ray()
