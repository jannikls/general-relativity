"""Actual switch, lapse integral and signed fold of the c0=0 solution."""
from events import *
@lru_cache(None)
def rule(n):
    def coeff(i):
        x,w=arb.legendre_p_root(n,i,weight=True)
        return (m(x.mid().str(185,radius=False))+1)/2,m(w.mid().str(185,radius=False))/2
    return [coeff(i) for i in range(n)]
def profiles(p,r,sg=-1):
    phi=1-sg*p/1000
    M=1/phi**2
    L=1-sg*p/(2000*phi)
    X=p*r**3/12
    c=-L*X
    F=2*r*(M-X)+c*c
    Y=-(1-2*sg*p/(1000*phi))*r**3/12
    return c,F,Y
def lapse_integral(p,r,sg,n):
    # rho=r*t^2. The integration end point is itself a coordinate jet.
    def f(t):
        R=r*t*t
        c,F,Y=profiles(p,R,sg)
        return 2*r*t*R*c*Y/(F*sqrt(F))
    return sum(f(t)*w for t,w in rule(n))
def initial(p0,r0,sg=-1,bad=0,n=128,incoming=False):
    r=var(r0,1)
    if p0:
        s=var(m('.001')/mp.log(4/m(p0)),0)
        p=4*exp(-m('.001')/s)
        rate=p*m('.001')/s**2
    else:p=rate=J(0)
    c,F,Y=profiles(p,r,sg)
    root=(1 if incoming else -1)*sqrt(F)
    I=lapse_integral(p,r,sg,n) if p0 else J(0)
    if incoming and p0:I=lapse_integral(p,J(2),sg,n)-I
    N=1+rate*I+bad*(r-r.val)
    return frame((1+c/r)*N,c/root,root*N/r,1,r),-p
def pullback(e,r):
    # y=t-t_f, post-ramp coframe is stationary
    return [[a,b+sqrt(2/r)/(1-2/r)*a,c,d] for a,b,c,d in e]
def seam():
    for R in ('2.00001','3.7','25'):
        ref=pullback(ramp(R,2,'4'),var(R,1))
        m0=test('post ramp in y '+R,ref,0)
        e,T=initial(0,R)
        m1=test('front '+R,e,T)
        q=difference(ref,e);f=peak(i-j for i,j in zip(m0,m1))
        print('  all two-jets gap',fmt(q),'64 momenta gap',fmt(f))
        assert q<tol and f<tol
    with mp.workdps(380):
        ref=initial(0,4)[0]
        for k in [32,64,128,256,512]:
            e,T=initial(4*mp.exp(-k),4,n=48)
            relative=abs((action(e)[1].val-T.val)/T.val)
            print('flatness 380 dps 1/(1000s)=',k,'two-jet gap',fmt(difference(e,ref)),'relative T error',fmt(relative))
            test('near departure',e,T,curved=True)
            assert relative<tol
        assert difference(e,ref)<m('1e-185')
    for sg in (-1,1):
        for p,R in [('.025','4'),('.6','2.1'),('.000003','100')]:
            e,T=initial(p,R,sg,n=192)
            test('outgoing '+str((sg,p,R)),e,T,sg,curved=True,detail=p=='.025')
            test('wrong f on departure',e,None,-sg,negative=True)
        test('lapse defect',initial('.025',4,sg,bad=m('1e-4'))[0],None,sg,negative=True)
    for p,r in [(0,'2'),('.01','2'),('.01','1.9999')]:
        e,T=initial(p,r,incoming=True)
        test('local incoming '+str((p,r)),e,T,curved=bool(p))
def fold(R0,n):
    # Time coordinate is R, signed spatial coordinate is z, r=R(1-z^2).
    # B remains the coefficient of dp. Subtract the pole directly in z.
    J.degree=3
    R=var(R0,0); z=var(0,1); x=1-z*z;r=R*x
    lo=m(0);hi=24/R.val**3
    for _ in range(52):
        t=(lo+hi)/2
        if profiles(t,R.val)[1]>0:lo=t
        else:hi=t
    p=J(lo)
    for _ in range(7):
        c,F,Y=profiles(p,R)
        p=p-F/(2*(R+c)*Y-2*F/(1000+p))
    assert norm(profiles(p,R)[1])<tol
    cR,_,YR=profiles(p,R)
    M=1/(1+p/1000)**2
    a=cR*cR/(2*R*M)
    def K(t):
        # Polynomial division by 1-t at fixed p. J=z*K(x).
        return sqrt(2*R*M*t*(1+t+t*t)-cR*cR*t**4*(1+t))
    def A(t):return 2*R**2*cR*YR*t**7/K(t)**3
    A0=A(J(1));A2=J({k[:-2]:v for k,v in A(x).d.items() if k.count(1)==2})
    c=cR*x**3;v=1+c/r
    dp=p.diff(0)
    numerator=c*x/K(x)-v*A0*dp
    assert peak(w for k,w in numerator.d.items() if 1 not in k and len(k)<=2)<tol
    divided=J({k[:-1]:u for k,u in numerator.d.items() if 1 in k})
    J.degree=2
    A0,p=A0.trunc(2),p.trunc(2)
    b=m('.001')/(p*log(4/p)**2)
    # z=1-t^2 smooths the integrand at r=0.
    E=b-A0+sum((A(1-(1-t*t)**2)-A0)*(2*t*w/(1-t*t)**2) for t,w in rule(n))
    w=E+A2*z
    e=frame(divided+v*dp*w,-2*R*c/K(x),x+K(x)*dp*(-A0+z*w)/r,-2*R*z,r)
    e=[[a.trunc(2) for a in row] for row in e]
    assert p.val*E.val<-mp.sqrt(R0)/8
    return e,-p,E,a.val
def turns():
    for R in (2,3,12):
        e,T,E,a=fold(R,320)
        sign=m('1.5')-2*a
        print('R',R,'pE',fmt(-T.val*E.val),'O/(rM)',fmt(sign))
        assert (sign<0)==(R==2)
        test('signed turn '+str(R),e,T,curved=True,detail=R==3)
        test('fold wrong f',e,None,1,negative=True)
        if R==3:
            d=norm(E-fold(R,420)[2])
            print('  finite part two-jet GL320 vs GL420',fmt(d))
            assert d<tol
            c=profiles(-T.val,m(R))[0]
            print('  reversed finite part jump |e0_R|',fmt(abs(2*(1+c/R)*T[0,]*E.val)))
            assert abs(2*(1+c/R)*T[0,]*E.val)>1

def both():
    for R,x in [(3,'2.1'),(12,'5')]:
        _,T,E,_=fold(R,320)
        p=-T
        r=var(x,1)
        c,F,_=profiles(p,r)
        bo=m('.001')/(p*log(4/p)**2)+lapse_integral(p,r,-1,240)
        for s,B in [(-1,bo),(1,2*E-bo)]:
            j=s*sqrt(F)
            # The R chart requires a third derivative of p in dp/dR.
            # Reconstruct it via implicit Newton in the R coordinate.
            J.degree=3
            q=p
            for _ in range(2):
                k,A,Y=profiles(q,var(R,0))
                q=q-A/(2*(var(R,0)+k)*Y-2*A/(1000+q))
            J.degree=2
            N=q.diff(0)*B
            e=frame((1+c/r)*N,c/j,j*N/r,1,r)
            assert s*B.val<0
            test('sheet '+str((R,x,s)),e,T,curved=True)
            test('wrong f sheet',e,None,1,negative=True)
            if R==3 and s==1:offaxis('return',e,T)
    offaxis('frozen',ramp(5,2,'.44'),0)
    offaxis('static',*static(9,'.88',-1))
    offaxis('rotated',*rotating('.02',3,-1))
    offaxis('fold',*fold(3,320)[:2])

if __name__=='__main__':seam();turns();both()
