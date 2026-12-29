if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""One-dimensional Cauchy probes through the physical basin, using independent root enclosures."""
from nodes256 import residual,P
from disks256 import *

def height(pt):
    b,u,c,trial,n=pt
    # Inexact proposals. Only the subsequent full infinite-disk evaluation certifies anything.
    def f(w,N):
        B,E,F,S,V=[a.mid() for a in coeffs(C(b),C(u),C(c),w,16)]
        t=(1-(S/N).sqrt()).mid()
        g=B+E+S+1
        for i in range(N-1,0,-1):
            t=((i*(i+E)+F)/(2*i*i+i*g-V-(i+1)*(i+B)*t)).mid()
        return (V+B*t).mid()
    w=trial if trial is not None else C(moving(u),R('1.72e-7'))
    x=w+R('.000001')
    for d,repeat in ([(3000,6),(22000,3)] if n<30000 else [(7000,2),(36000,3)]):
        fx=f(x,d)
        for _ in range(repeat):
            fw=f(w,d)
            x,fx,w=w,fw,(w-fw*(w-x)/(fw-fx)).mid()
    err=residual(b,u,c,w,n,16)
    assert err<R('1e-44' if n<30000 else '1e-59'),err
    return w.imag+R(0,err)
def probe():
    # Both sides lie in the analytic extension. An interior point avoids one-sided issues.
    h=R('1e-13')
    g,u,c=R('.08249'),R('.44959'),R('.000001')
    a=(1-g*g).sqrt()
    def point(t):
        A=a-t/2
        return (1-A*A-c-t).sqrt(),u-t/80,c+t,None,27000
    # On |t|<=1e-4, |b(t)-.082|<.002. Use only the inscribed coordinate disks.
    r=R('1e-4')
    assert abs(g-R('.082'))+(c+abs(a-1)*r+r*r/4)/g<R('.002')
    assert abs(u-R('.4489'))+r/80<R('.001') and abs(c-R('.001'))+r<R('.002')
    lo,m,hi=map(height,[point(-h),point(zero),point(h)])
    err=2*r0*h*h/(r**4*(1-(h/r)**2))
    ans=(lo+hi-2*m)/(h*h)+R(0,err)
    print('physical point sqrt(1-.08249^2),.44959,.000001')
    print('D2 in direction (-1/2,-1/80,1)',ans.str(14))
    assert R('1.17419e-8')<ans<R('1.17421e-8')
def signs():
    # Physical directions, independent of the interpolation. Complex circles fit the enlarged ellipses.
    h=R('1e-13')
    for label,B,U,C0,fixed,sign in [
        ('unshifted fixed a','.083375','.449625','0',True,1),
        ('basin fixed a','.08249','.44959','.000001',True,-1),
        ('exterior left fixed b','.072','.4454','.002',False,-1),
        ('exterior right fixed b','.092','.4524','0',False,-1)]:
        b,u,c=map(R,(B,U,C0))
        r=R('1e-4')
        if fixed:assert abs(b-R('.082'))+r/b<R('.008')
        assert abs(c-R('.001'))+r<R('.002')
        def pt(t):return (b*b-t).sqrt() if fixed else b,u,c+t,None,27000
        # The conditional expression above selects only the first tuple component.
        y,z=map(height,[pt(h),pt(-h)])
        slope=(y-z)/(2*h)+R(0,r0*h*h/(r**3*(1-(h/r)**2)))
        assert (slope>R('8e-8') if sign==1 else slope<R('-2e-8' if fixed else '-3e-7'))
        if sign==1: assert R('8.35733e-8')<slope<R('8.35734e-8')
        print(label,slope.str(13))
def gradient():
    x,y,a,u=map(R,(P.parent/'peak/max1.seed').read_text().split())
    b=(1-a*a).sqrt()
    h=R('1e-13')
    r=R('.002')
    # 6th-order derivative weights. The univariate Cauchy disks are inside the two ellipse minor axes.
    assert abs(b-R('.082'))+r<R('.008') and abs(u-R('.4489'))+r<R('.004')
    points=[(b+i*h if j==0 else b,u if j==0 else u+i*h,zero,C(x,y),52000)
            for j in range(2) for i in (-3,-2,-1,1,2,3)]
    yj=list(map(height,points))
    err=R(110)/60*r0*(3*h/r)**7/h/(1-3*h/r)
    vals=[sum(i*t for i,t in zip((-1,9,-45,45,-9,1),yj[k:k+6]))/(60*h)+R(0,err) for k in (0,6)]
    norm=abs(a*vals[0]/b)+abs(vals[1])
    print('Kerr |gradient| upper',norm.upper().str(12))
    assert norm<R('9.13e-54')
    gain=norm*norm/R('2e-7')
    assert y-R('1e-59')>R('1.72440400090661477061063485269570695e-7')
    assert y+R('1e-59')+gain<R('1.72440400090661477061063485269570696e-7')
    print('PASS stationary bracket, gain <=',gain.upper().str(12))
if __name__=='__main__':
    probe()
    signs()
    gradient()
