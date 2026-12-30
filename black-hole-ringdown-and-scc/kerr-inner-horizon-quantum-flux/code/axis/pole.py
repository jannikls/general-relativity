"""Independent T1-T9 constants using Arb and exact polynomial algebra.
Decimal band inputs are from the prose."""
import os

import sympy as sp
from flint import arb as R, ctx
ctx.prec=220
ctx.threads=1
if not __debug__: raise RuntimeError('Assertions required')
def fmt(x):return x.str(21,radius=False)
d2=R(19)/100; a=1-d2; d=d2.sqrt(); pi=R.pi()
ap=2*pi*(1+d)/d; am=2*pi*(1-d)/d
assert ap>R('20.6') and am>R('8.12') and ap+am<29 and (1-d)/(pi*d2)<1
A=lambda x:x*x+a
D=lambda x:(x-1)**2-d2
N=R(31)/2
def identities():
    r,e,t=sp.symbols('r e t',real=True)
    b=sp.Rational(81,100)
    z=r*r+b; q=z-2*r
    B=(q+r*sp.diff(q,r))*z-3*r*r*q
    assert sp.expand(B-2*r*(r*r-b)-b*q)==0
    F=e*q*z*z+q*B
    derivative=sp.Poly((z*F.diff(r)-4*F*z.diff(r)).subs(r,t+sp.Rational(7,5)),t)
    c=derivative.all_coeffs()
    assert len(c)==8
    for j,x in enumerate(c):
        assert sp.degree(x,e)<=1
        for coef in [x.subs(e,0),x.diff(e)]:
            if j<4: assert coef<=0
            elif j>4: assert coef>0
    print('T3 exact derivative coefficients',c)
    # Upper circle, eliminate ordinate in |.|^2. Isolate real roots exactly.
    x,y=sp.symbols('x y',real=True)
    def re(f):
        f=sp.expand_complex(f.subs(r,1+x+sp.I*y)).as_real_imag()[0].expand()
        return sp.rem(f,y*y+x*x-sp.Rational(19,100),y).expand()
    def mod(f):return re(f*f.subs(r,2+2*x-r))
    m=mod(z)
    pol=re(q*(z.subs(r,2+2*x-r))**2)
    s=sp.cancel(-pol/(sp.Rational(19,100)-x*x))
    assert sp.denom(s).is_number
    for p in [s,sp.Rational(9,16)*m**3-mod(q.diff(r)*z-4*r*q),sp.Rational(121,400)*m**3-mod(B)]:
        poly=sp.Poly(p,x)
        assert poly.eval(0)>0 and poly.count_roots(-sp.Rational(436,1000),sp.Rational(436,1000))==0
    print('T5 exact arc sign and both squared norm gaps by real-root counts')
def series(k,p):
    # First 30 terms plus geometric remainder starting at n=N+30.
    assert k>0
    m=N+30
    ratio=(-k).exp()*(1+1/m)**p
    assert ratio<1
    return sum((N+i)**p*(-k*(N+i)).exp() for i in range(30))+m**p*(-k*m).exp()/(1-ratio)
def arc(u):
    v=d2/u
    r=1+(u+v)/2; h=(u-v)/2
    return (A(r)/h,h,(r-1)/(2*h)-r*h/A(r),r)
def arc_cost(u,c):
    v=d2/u; h=arc(u)[1]
    assert pi*(R('1.905')**2+u**2+v**2+(u**4+v**4)/16)/h**2<c
    assert pi*d2/(4*h*h)<R('.1')
def high_degree():
    data='''.64 4.25 .928 1.893
.74 4 .849 1.687
.84 3.75 .767 1.496
.99 3.5 .730 1.262
1.19 3.25 .711 1.004
1.29 3.25 .611 .924
1.54 3.25 .537 .746
1.79 3 .483 .516
2.14 3 .374 .337'''
    low=R(0)
    assert (1+a*R('.18')**2).sqrt()<R('1.02') and (1+a*R('.4')**2).sqrt()<R('1.07')
    assert 2*(1+2*a*R('.4')**2+1/N**2)<3
    assert (R('.1')/N).exp()<R('1.02')
    for j,row in enumerate(data.splitlines(),1):
        l,u,b,gap=map(R,row.split()); right=u*u/l
        M=max(arc(l)[0],arc(right)[0])
        assert arc(l)[2]>0 and arc(right)[2]<0 and (u/l).log()>gap and b*gap*N>1
        arc_cost(u,30)
        t=R(j)/50; s=t-R(1)/50
        assert b*b < 1-(M*t)**2-d2/(4*(arc(l)[1]*N)**2)
        P=2*M*(9*(R('1.02')/b)**2+4)
        k=2*b*gap-30*t**2
        if j==1:
            val=3*P/50*R('1.02')/(R('8.12')*R('20.6'))*series(k,2)
        else:
            assert (1-(-2*am*s*N).exp())/2 > R('.47') and R('2.04')/(2*R('.47')**2)<5
            val=15*P*t*t/50*series(k+R('28.7')*s,4)
        print('T4 band',j,fmt(val)); low+=val
    u=R(3); arc_cost(u,26)
    m1,h1,_,r1=arc(R(1)); m,h,z,_=arc(u)
    assert ((1+3/N**2)/R('.18')**2+a)/m1**2<R('.5')
    assert max(m1,m)<R('8.3') and R('8.3')*u.log()<R('9.5')
    assert 3/(R('.18')*N)+19<21 and 21/m.sqrt()<R('10.5')
    assert abs(z)*R('10.5')+2*m.sqrt()<6
    assert (36/N**2+(R('1.07')*R('10.5'))**2)/2 <70
    for t in map(R,['.18','.4']):assert (R('28.7')-26*t)*t>R('4.32')
    mid=3*5*70*R('.4')**2*R('.22')*series(R('4.32'),6)
    return low,mid
def ultraviolet():
    W=R('6.2')
    assert 1/R('.4')**2+a<R('7.1')
    assert pi*d*(R('.75')*R('7.1')/4+R('.55')/W)<R('2.1')
    assert R('3.24')>R('7.1')*R('.436')
    assert 2*(R('7.1')+a+1/W**2)<17
    assert 2*(R('1.01')**2*R('4.2').exp()+R('.001'))<150
    assert 2*((R('4.06')-ap)*W-R('2.1')).exp()<R('2e-6')
    assert (-am*W).exp()<R('1e-6') and (R('2.1')-R('4.06')*W).exp()<R('.5')
    return 17*150*W**3*(-R('8.12')*W).exp()/(R('8.12')-3/W)
def infrared():
    H=lambda r:r*r/A(r)**2
    w=R(1)/200
    start=R('1.45')
    for l,r in [(start,R(2)),(R(2),R(4))]:
        assert 2*l*(l*l-a)*D(l)/A(r)**4>w**2
        assert (r-l)*A(r)/D(l)<212 and (r-l)/A(r)>R('.114')
    assert H(2)-H(4)>H(start)-H(2)
    assert 8+5*R(9).log()<20 and R('.81')*5>4
    for c,lim in [('.75','1'),('.5','.65')]:
        assert R(c)+5*w*(R(c)/w).log()<R(lim)
    r=R('.75')/w
    K=((2+a/r)/(2*r*r)+a*w*w/r)/w
    assert K/(1-K)<R('.01')
    c=1-(20*w)**2/2
    assert c*(c-R('.01'))*(H(2)-H(10))-R('.01')*w>R(2)/13
    assert 2*D(2)/A(2)>R('.25')+a*w*w
    assert (1-R('.65')**2/2)*A(2).sqrt()*(R('.5')*(R('.5')-w))*(1-R(99)**(-3))/3>R('.13')
    assert a+A(2)**2/a<30
    caps=[50,19,12,9,8,7,7,7,7,7,7,7,8,8,9]
    mu=2*D(2)/A(2)
    for l,cap in enumerate(caps):
        L=l*(l+1)
        B=R(['28.8','6.8','2.7','1.4'][l]) if l<4 else R(18)/L
        assert (H(start)-H(2)+R('.114')*L-212*w*w)*B>2
        t=R(169) if l==0 else B*(w*B+R('1.3'))/R('.13')
        # Legendre polynomial on imaginary axis, absolute coefficients.
        def leg(x):
            p,q=R(1),x
            for k in range(1,l):p,q=q,((2*k+1)*x*q-k*p)/(k+1)
            return p if l==0 else q
        from flint import acb
        p=abs(leg(acb(0,1)/d))/leg(1/d)
        upper=p*p*(B*B/A(2)+4*A(2)/((a*(l+1)-mu)*(a*l+mu)))
        exponent=120*pi*p*w*w/(a*(2*l+1))
        assert exponent<1
        j=30*pi*upper/(1-exponent)
        mass=R(2)/22**2
        for k in range(22):
            if k!=l:
                gap=abs(k*(k+1)-L)-(a*w*w if k>l else 0)
                mass+=(k+R('.5'))/gap**2
        assert mass<1 and ((l+R('.5')).sqrt()+a*w*w)**2<l+R('.5002')
        bound=(l+R('.5002'))*(j+29*t)/(2*R('20.6')*R('8.12'))
        print('T8',l,fmt(bound),'<',cap)
        assert bound<cap
    return sum(caps)*((R(3)/2)**16/10**10)**3/3
if __name__=='__main__':
    identities()
    vals=[*high_degree(),ultraviolet(),infrared()]
    for x,k in zip(vals,[2700,10,11000,20]):
        assert x*10**21<k
        print('in 1e-21 F units',fmt(x*10**21),'<',k)
    print('PASS tail arithmetic')
