"""Supply test coframes only. EL below always means raw.action."""
from raw import *
from functools import lru_cache
from flint import ctx,arb
ctx.dps=mp.dps+20
tol=m('1e-110')
def norm(j):return peak(j.d.values())
def difference(a,b):return max(norm(i-j) for u,v in zip(a,b) for i,j in zip(u,v))
good=[];badrows=[]
def test(label,e,T,sign=-1,*,negative=False,curved=False,detail=False):
    residual,t,mom,d=action(e,sign)
    error=peak(residual)
    assert len(residual)==16 and d
    if negative:
        badrows.append(error)
        print('CONTROL',label,'maxEL',fmt(error))
        assert error>m('1e-40'),(label,error)
        return
    good.append(error)
    dt=norm(t-J(T).trunc(1))
    print(label,'det',fmt(d),'T',fmt(t.val),'maxEL',fmt(error),'T jet error',fmt(dt),end='')
    if curved:
        rs=ricci2(e)
        lower=(t.val**2/2000)**2/(4*(1+sign*t.val/1000)**2)
        print(' Ricci^2',fmt(rs),'bound',fmt(lower),end='')
        assert rs>0 and rs>=lower*(1-m('1e-80'))
    print()
    if detail:print('  EL row-major',' '.join(fmt(v) for v in residual))
    assert error<tol and dt<tol,(label,error,dt,t.d)
    return mom
def static(r0,v0,sign,broken=0):
    # Proper-distance IVP at a point of the large-r branch.
    r,v,N=J(r0),J(v0),J(1)
    def ratio(T):return sign*T*T/(2000+2*sign*T)
    def alg(t):return v.val*t-2*(v.val-1)**2/r.val**2+(v.val-1)*ratio(t)
    T=J(mp.findroot(alg,0))
    for _ in range(2):
        P=((1-v*v)/(2*r)+r*ratio(T)/4)/v
        # Differentiate the algebraic relation once and solve the 2 by 2
        # linear system for dT/distance and dv/distance.
        Fv=T-4*(v-1)/r**2+ratio(T)
        Fr=4*(v-1)**2/r**3
        Ft=v+(v-1)*sign*T*(4000+2*sign*T)/(2000+2*sign*T)**2
        h=(v-1)*sign/(1000+sign*T)
        dT=-(Fr*v+Fv*v*P)/(Ft-h*Fv)
        r,v,N,T=(x.val+y.integ(1) for x,y in
                 ((r,v),(v,v*P-h*dT+broken),(N,N*P),(T,dT)))
    assert T[1,] and T.val>0
    return frame(N,0,0,1,r),T
def rotating(s0,r0,sign,usign=1,vs=1,ys=1,broken=0):
    # Set N=1+s-s0 on the cylinder, integrate the Taylor series in radius.
    s,r=var(s0,0),var(r0,1)
    phi=1+sign*s/1000
    M=1-log(phi)
    b=sign*s*s/(8000*phi)
    u=usign*sqrt(1/r+(s/4-b)*r*r/3)
    v=vs*sqrt(1+(1-2*M)/r+(s/4+b)*r*r/3)
    y=ys*sqrt(1-v*v)
    v0=J({k:c for k,c in v.d.items() if 1 not in k})
    N=v*((1+s-s.val)/v0+((u.diff(0)+u*sign/(1000*phi)+broken)/v**3).integ(1))
    e=frame(N,0,-u*N/v,1/v,r,v,y)
    tors=spacetime(e)
    a=[sum(e[i][k].val*tors[k,2,3].val for k in I)/r.val**2 for i in I]
    assert abs(sum(eta[i]*a[i]**2 for i in I)-4*y.val**2/r.val**2)<tol
    return e,s
def root(r,L,Q):
    # Strictly decreasing central interval, safeguarded Newton in j.
    d=1-2/r
    v=1+L/r
    hi=sqrt((2+L)/r);lo=-hi;j=m(0)
    for it in range(400):
        h=sqrt(d+j*j)
        f=r*(mp.asinh(j/sqrt(d))-j*v/(d*h))-Q
        if abs(f)<m('1e-154'):return j
        if f>0:lo=j
        else:hi=j
        x=j-f*h**3/(r*(h*h-v))
        j=x if lo<x<hi else (hi+lo)/2
    raise ArithmeticError((r,L,Q,f))
def ramp(r0,leg,time,alt=False,broken=0,diagnose=False):
    r=var(r0,1); d=1-2/r
    delta=m(1)/200 if alt else m(1)
    A=m('1.25') if alt else m('.4')
    h=1-delta
    ji=-1/r;jf=-sqrt(h*h+2*r*delta)/r
    def flux(j,L):return r*(asinh(j/sqrt(d))-j*(1+L/r)/(d*sqrt(d+j*j)))
    qi,qf=flux(ji,-1),flux(jf,-h)
    sf=(2-h)/(d*(-r*jf)); gap=(qf-qi)/delta-sf
    a,b=(sf-m('.89')*gap,sf-gap/20) if alt else (sf-gap/A,sf)
    def step(z):
        if z.val<=0:return J(0)
        if z.val>=1:return J(1)
        return 1/(1+exp(1/z-1/(1-z)))
    # Set the time origin on this cylinder. Only derivatives of clocks
    # appear, and the inactive step is constant in an open neighborhood.
    t=var(time,0)
    k=step(t-(a+broken).integ(1)) if leg==1 else J(1)
    l=step(t-(b+broken).integ(1)) if leg==2 else J(0)
    L=-1+delta*((1+A)*l-A*k)
    q=qi+delta*((1+A)*b*l-A*a*k)
    if not k.val:j,x,y=ji,J(1),J(0)
    elif l.val==1:j,x,y=jf,J(1),J(0)
    else:
        j=J(root(r.val,L.val,q.val))
        for _ in range(3):
            f=sqrt(d+j*j)
            j=j-(flux(j,L)-q)*f**3/(r*(f*f-1-L/r))
        x=(1+L/r)/sqrt(d+j*j)
        y=sqrt(1-x*x)
        assert 0<x.val<1 and norm(flux(j,L)-q)<tol
        if diagnose:
            if l.val and not alt:
                coeff=(1-x.val)*r.val/L.val**2
                print('  divided endpoint r(1-x)/L^2',mp.nstr(coeff,25))
                assert abs(coeff-m(1)/12)<m('1e-14')
            else:
                print('  central vs outer jump',fmt(j.val-jf.val))
                assert j.val-jf.val>m('1e-4')
    v=sqrt(d+j*j)
    return frame(v,j/d,j,v/d,r,x,y)
def cartesian(R,slow=False):
    # Full four-coordinate jet in a non-axis-aligned direction.
    a=[var(R*i/7,j+1) for j,i in enumerate((2,-3,6))]
    r=sqrt(sum(b*b for b in a));n=[b/r for b in a]
    j=-sqrt(2/r) if slow else -1/r
    D=1-2/r;v=sqrt(D+j*j)
    return [[v]+[b*j/D for b in n]]+[[b*j]+[int(i==k)+(v/D-1)*b*c for k,c in enumerate(n)] for i,b in enumerate(n)]
def decay():
    J.degree=4
    for slow in (False,True):
        last=None
        for R in map(m,('32','1e3','1e5','1e9','1e15')):
            S=spacetime(cartesian(R,slow))
            assert len(S)==64 and all(not v for w in S.values() for k,v in w.d.items() if 0 in k)
            vals=[peak(w[idx]*mp.fprod(factorial(idx.count(i)) for i in I)
                       for w in S.values() for idx in product((1,2,3),repeat=d) if tuple(sorted(idx))==idx)
                  for d in range(4)]
            scaled=[x*R**(2+i) for i,x in enumerate(vals)]
            print('r=',fmt(R),'slow' if slow else 'fast','r^(2+d) max |partial^d S| d=0..3',*(fmt(x) for x in scaled))
            if last:
                rates=[-mp.log(x/y)/mp.log(R/prev) for x,y in zip(vals,last)]
            last=vals;prev=R
        print('  last secant decay exponents',*(mp.nstr(x,13) for x in rates))
        assert peak(x-(m('1.5') if slow else 2)-i for i,x in enumerate(rates))<m('1e-8')
    J.degree=2
    test('Cartesian fast',cartesian(m('41')),0)
def branches():
    for sign in (-1,1):
        for r,v in [(8,'.87'),(100,'.98995'),(10000,'.999899995')]:
            e,T=static(r,v,sign)
            test('static '+str((r,sign)),e,T,sign,detail=r==8)
            print('  r^4 T',fmt(T.val*r**4),'dT/dl',fmt(T[1,]))
            test('static wrong f',e,None,-sign,negative=True)
        test('static drift',static(8,'.87',sign,m('.0001'))[0],None,sign,negative=True)
        for t,r,us,vs,ys in [('0',4,1,1,1),('0.02',4,-1,1,-1),('-.012',5,1,-1,1)]:
            e,T=rotating(t,r,sign,us,vs,ys)
            test('rotated '+str((t,r,sign,us,vs,ys)),e,T,sign,detail=t=='0.02')
            test('rotated wrong f',e,None,-sign,negative=True)
        test('rotated bad lapse',rotating('0.02',4,sign,broken=m('.001'))[0],None,sign,negative=True)
def frozen():
    for alt in (False,True):
        for r in ('2.00001','3.7','32','1e4','1e8'):
            for leg,t in [(1,'.23'),(1,'.66'),(1,'2'),(2,'.35'),(2,'.75')]:
                test('ramp '+str((alt,r,leg,t)),ramp(r,leg,t,alt,diagnose=not alt and t=='2'),0,
                     detail=r=='3.7' and t in ('.23','.35'))
            for leg in (1,2):
                test('shifted clock',ramp(r,leg,'.4',alt,broken=m('1e-4')),0,negative=True)
    for t in ('.975','.98'):
        test('double root '+t,ramp('5',2,t,diagnose=True),0)

def exceptional():
    # A constant-radius Einstein product with a nonzero constant scalar.
    T=m(10);phi=1-T/1000;R=sqrt(4000*phi/T**2)
    S=-(R*R*T+2)/4;C=sqrt(1+S*S)
    a=exp(var(0,0)/R)
    e=frame(C,a*S,S,a*C,J(R))
    test('constant-radius product',e,T)
    test('product wrong action',e,None,1,negative=True)
    for sg in (-1,1):
        # Rotating equilibrium. Integrate M and the radial scale factor
        # only to the order needed by the unreduced equations.
        J.degree=3
        s=var('-.25',0);phi=1+sg*s/1000
        nu=sg/(1000*phi); t=s/4;b=sg*s*s/(8000*phi)
        r=1/sqrt(-t-b)
        M=J(5)
        for _ in range(3): M=5-((2*M-2*r/3)*nu).integ(0)
        u=sqrt((2*M-2*r/3)/r+(t-b)*r*r/3)
        N=r.diff(0)/u
        X=M/r**2+2*r*b/3
        Z=exp(-(N*X/u).integ(0))
        e=frame(N,0,0,Z,r,0,1)
        J.degree=2
        e=[[z.trunc(2) for z in row] for row in e]
        test('rotating equilibrium '+str(sg),e,s,sg)
        test('equilibrium wrong action',e,None,-sg,negative=True)
        # Rotating turn. Coordinates (T,v), free common finite part 7.
        J.degree=4
        s,v=var(0,0),var(0,1)
        phi=1+sg*s/1000;nu=sg/(1000*phi)
        t=s/4;b=sg*s*s/(8000*phi)
        M=1-log(phi)
        r=J(1)
        for _ in range(4):
            qr=(2*M-1)/r**2+2*(t+b)*r/3
            r=r-(1+(1-2*M)/r+(t+b)*r*r/3-v*v)/qr
        qr=(2*M-1)/r**2+2*(t+b)*r/3
        u=sqrt(1/r+(t-b)*r*r/3)
        us=(m('.25')-(t-b)*nu)*r*r/(6*u)
        W=2*(us+u*nu)/qr
        N=7*v+J({k:d/(k.count(1)-1) for k,d in W.d.items() if k.count(1)%2==0})
        def divide(f):
            assert peak(d for k,d in f.d.items() if 1 not in k and len(k)<=3)<tol
            return J({k[:-1]:d for k,d in f.d.items() if 1 in k})
        e=frame(N,0,divide(r.diff(0)-u*N),divide(r.diff(1)),r,v,sqrt(1-v*v))
        J.degree=2
        e=[[z.trunc(2) for z in row] for row in e]
        test('rotated fold '+str(sg),e,s,sg,detail=True)
        test('rotated fold wrong action',e,None,-sg,negative=True)

def rechart(e):
    # Dense coordinate change, independent constant Lorentz change.
    A=mat(lambda i,j:m(int(i==j))+m(1)/(7+i+3*j))
    u=[m(1)/7,m(2)/7,m(-3)/7]
    n=sum(x*x for x in u)
    B=mat(lambda i,j:((1+n) if i+j==0 else 2*u[max(i,j)-1] if min(i,j)==0 else
        (1-n)*int(i==j)+2*u[i-1]*u[j-1])/(1-n))
    assert peak(sum(eta[k]*B[k][i]*B[k][j] for k in I)-eta[i]*int(i==j) for i,j in product(I,repeat=2))<tol
    dx=[sum(var(0,k)*A[i][k] for k in I) for i in I]
    def sub(y):return sum((a*mpoly(key) for key,a in y.d.items()),J(0))
    def mpoly(idx):
        f=J(1)
        for k in idx:f=f*dx[k]
        return f
    tmp=mat(lambda i,j:sub(e[i][j]))
    return mat(lambda i,j:sum(B[i][k]*tmp[k][l]*A[l][j] for k,l in product(I,repeat=2))),sub
def offaxis(label,e,T):
    f,sub=rechart(e)
    test('mixed chart '+label,f,sub(J(T)),detail=True)
    f[1][2]+=m('0.001')*var(0,0)
    r=action(f)[0]
    badrows.append(peak(r))
    print('CONTROL mixed chart',label,'minEL',fmt(min(map(abs,r))),'maxEL',fmt(peak(r)))
    assert min(map(abs,r))>m('1e-30')

if __name__=='__main__':decay();branches();exceptional();frozen()
