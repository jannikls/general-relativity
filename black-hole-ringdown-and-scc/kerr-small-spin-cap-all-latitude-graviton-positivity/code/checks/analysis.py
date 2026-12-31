"""Fresh calculations using python-flint. No package code, rates, or numerical outputs imported."""
from flint import ctx,arb as R,arb_series
from math import factorial
def prove(c,*data):
    if not c: raise ArithmeticError(data)
def log(label,*numbers): print(label,*[v.str(21) if isinstance(v,R) else v for v in numbers])
def failure(bits):
    ctx.prec=bits;ctx.cap=5
    a,p,xi,spin,delta=R('1e-8'),R(1)/20000,R(100),-2,R(-10)
    d=(1-a*a).sqrt();v=d*(1+d)/2; L=(p*v).sqrt()
    mu=(p*(1+d)/2)**2*d
    b=p*xi;k=b*b-p.sqrt()*delta
    start=(a*xi).asin()
    def exact(q):
        phi=start+q*(a/L)
        X=phi.sin()/a;cos=phi.cos()
        f=(X*(mu*X+spin*a*a)-k*d)/(L*cos)
        h=(4*spin*mu*X+(7-1/(cos*cos))*(a*a/4))/(L*L)
        return f,h
    F,H=exact(arb_series([0,1]))
    shift=(H[1]-4*spin*F[2])/(2*F[1])
    q=(-F[1]+(F[1]**2-4*F[0]*F[2]).sqrt())/(2*F[2])
    f,h=exact(q)
    W=F[0]+q*(F[1]+q*F[2])
    prove(W.contains(0))
    sub=H[0]-2*spin*F[1]-shift*(shift+2*F[0])
    diff=abs(f*f+h-((W+shift)**2+4*spin*(F[1]/2+q*F[2])+sub))
    root=R('1.01')*a**2*q**2*(q*(2*xi/3+q/(6*p.sqrt()))+abs(delta)/(2*p))
    hel=R('1.01')*a**2*q**2*(10*xi+2*abs(delta)/(b*p.sqrt()))
    paper=diff/(hel+root*root)
    app=diff/(hel+2*root*root+R('1e-40'))
    log('Matched series bits, t, q, W, residual, basic ratio, reinforced ratio',bits,k+p*p/4,q,W,diff,paper,app)
    cubic=H[3]/(a*a)
    log('H cubic/a², leading prediction',cubic,-2*spin/(3*p.sqrt()))
    prove(paper>app>R('1.00051'),paper,app)
for bits in (256,512):failure(bits)
ctx.prec=220
p=R('1e-7')
B2=R('1e-16')/p**(R(4)/3)
A2=R('1e-16')*(10**12+60/p**(R(3)/2))
AB=(A2.sqrt()**R('0.5'))*R('1e-12')/p # sqrt(A)*a^(3/2)/p
log('B² A² AB',B2,A2,AB)
prove(B2<R('2.16e-7') and A2<R('.0171')**2 and AB<R('1.31e-6'))
for t in (4,10):
    Z=A2.sqrt()+R('1.001')*t*B2.sqrt()
    shift=t*(R('.51')*Z**2+R('1e-14'))
    poly=((15+4*t+2*t*t)*(8+2*t+10*t*t+2*t**3+t**4)+4+16*t+16*t*t+4*t**3)*R('5e-7')
    log('coordinate endpoint, z, |v-U|, P*',t,Z,shift,poly)
    prove(Z<R('.022') and (t>4 or (shift<R('.001') and poly<R('.02'))))
# Envelope for the disk trial using moments E[v^j] with L=1 and explicit scale powers.
moment=lambda j:R(factorial(j))/2**j
L=R(12099)
lin=((4*R(32)/9*moment(3)+128*moment(1)+R('.95')**2*moment(1))/2).sqrt()
quad=2*R('1.34')**2*moment(4).sqrt()
comm=(2*R('.01')*240000+2*300+12*L)*(-L/200).exp()
log('disk linear, quadratic, cutoff commutator, lost norm squared',lin,quad,comm,(-L/100).exp())
prove(lin<R('6.14') and quad<R('4.41') and comm<R('1e-19') and (-L/100).exp()<R('1e-51'))
prove(2*R(2).sqrt()<R('2.829') and R('.67')+R(2).sqrt()+R('3.02')*R('1.001')/L.sqrt()<R('2.2'))
prove(R('1.34')**2*R('1.99')>R(32)/9 and R('.95')**2*R('1.99')**2>R(32)/9)
prove((R('4.41')+2+R(2).sqrt()+R('.002'))*R('1.00001')<R('8.1'))
# Worst finite-spin heat factors
log('thermal mesh time, additional spin, center shift',R(10)/99999,2*4000*R('1e-8')*(R(20)/99999).sqrt()*R('1.00001'),R(20)*(R('1e-16')*784+R('2.001e-10'))/R('5e-9').sqrt())
prove(2*4000*R('1e-8')*(R(20)/99999).sqrt()*R('1.00001')<R('1.2e-6'))
prove(R(20)*(R('1e-16')*784+R('2.001e-10'))/R('5e-9').sqrt()<R('.0005'))
# Independent payment of the exterior losses. Larger common multiplier, faster convergence
# from narrower shells, no first-valid switching rule. Include all g <= .53.
pi=R.pi(); V=1/(4*pi*pi); H0=1/(2*pi)
x=R('3.55998')
prove(x*R('.53')**2<1)
def bose(t):return t/((2*pi*t).exp()-1)
def vol(a,b):return V*(b**3-a**3)/3
def mass(E,u,p,s=None,l=0,eta=1,adverse=False):
    if s is None:s=1/E
    h=R('2.001')*l*s*p.sqrt() if adverse else R(0)
    prove(h<1 and 0<s<=1)
    w=(R('1.000001')*(8*s*(2*s*p).sqrt()+2*l*u*(2*s).sqrt())+R('.00002'))/(1-h).sqrt()
    # direct evaluation of Rayleigh integral, retaining the error function
    m=(1+pi.sqrt()*w*(w*w/4).exp()*(1+(w/2).erf())/2)/(1-h)
    bridge=1+R(4).log()*(m-1)
    exponent=E*s
    if l:
        prove(eta<1 and l<20 and s>R('.0001'))
        exponent+=l**2*R('1.000001')/(4*s*eta)+R('.0006')
    return R('1.003')*2*(8*s*u).cosh()*exponent.exp()*bridge/(s*(1-R(eta)).sqrt() if l else s)
def tails(m,start,stop,xi,rate='0.65894',grow=False):
    total=R('1e-29');m=R(m)
    while m<1000001:
        nxt=m*R('1.035')
        E=nxt**R('1.5')
        loss=(R('.44')*m+H0)*R('1.00001')*(-m*R(rate)).exp()
        if grow:stop=R('3.6')*max(R(24),((E+2)/R('.0571')).root(3))
        total+=loss*vol(start,stop)*mass(E,stop,stop/xi)
        m=nxt
    prove(m>1000000)
    return total
bl=R('.00101')
common=R('1e-7')+V*H0*R('1e-23')*(R(64)*10**18/3+10**9)+H0*vol(0,bl)*mass(R(28),bl,bl)+tails('9.2',0,bl,1,'.0669')
ec=R(55)**R('1.5'); xD=R('3.6')
direct=tails(55,0,None,xD,grow=True)+R('1e-29')
for u,h in ((R('.02'),H0),(R(24),bose(4))):direct+=vol(0,u)*h*mass(ec,xD*u,u)
for i in range(24,120):
    u=R(i+1);direct+=vol(i,u)*bose(R('.011')*i*i)*mass(u**3,xD*u,u)
strip=vol(0,R('.1'))*H0*mass(R(20)**R('1.5'),R('.1'),R('.001'))+tails(20,0,R('.1'),100)
mid=tails(55,0,R(12),x)
for u,h in ((R('.005'),H0),(R(12),bose(4))):mid+=vol(0,u)*h*mass(ec,u,u/x)
t3=R(0)
for i in range(1,49):
    u=R(i)/4
    for side in (False,True):
        l=R(1)
        t3+=vol(u-R('.25'),u)*H0*(-60*l).exp()*mass(ec,u,u/x,R('.012'),l,R('.85'),side)
log('independent common, direct before reserve, strip, T3',common,direct,strip,t3)
mid+=t3
# Select switches on 1/5-wide strips. Distinct from both of the supplied searches.
t5=R('1e-6')
for i in range(60,140):
    a=R(i)/5;b=R(i+1)/5;p=b/x
    dist=a*a/(2*p.sqrt())
    def price(m):
        E=R(m)**R('1.5')
        thermal=vol(a,b)*bose(a*a/2)*mass(E,b,p)
        options=[]
        for j in (2,3,4,5,6):
            s=R(j)/(10*b); eta=R('.88')
            l=dist/(1/(2*eta*s)+4*s*b*b)
            options.append(vol(a,b)*H0*(-l*dist).exp()*mass(E,b,p,s,l,eta))
        high=R('1e-29');v=R(m)
        while v<2001:
            upper=v*R('1.03')
            high+=vol(a,b)*mass(upper**R('1.5'),b,p)*(R('.44')*v+H0)*R('1.00001')*(-v*R('.65894')).exp()
            v=upper
        prove(v>2000)
        return high+thermal+min(options,key=float)
    t5+=min(map(price,(20,24,28,30,32,36,40,44,50)),key=float)
mid+=t5
log('independent T5',t5)
for label,val,bound in [('common',common,'.000003'),('direct',direct+R('.000003'),'.00007'),('mid',mid+R('.000003'),'.00125'),('far',mid+strip+R('.000003'),'.002')]:
    log(label,val,bound);prove(val<R(bound),label,val)
print('PASS independent deductions')
