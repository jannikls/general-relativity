"""Direct Acb barrier for h(f'/f-3r/h-w1). The ray uses a compact coordinate."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
from flint import arb as B, acb as C, ctx
import sys
ctx.prec=int(sys.argv[1])
assert ctx.prec in (256,512)
def box(a,b):return B(a).union(B(b))
I=C(0,1); z=box(0,B(3)/250); j=box(0,B(1)/48)
a=box(0,B(1)/20); q=box(0,B(3)/10); d=(1-a*a).sqrt()
rp=1+d; rm=1-d; V=B(1)/20
def scaled(r,h0):
    # r = true radius times h0. W=w1/h0^2, Wp=w1'/h0^3
    t=h0; H=r*r+a*a*t*t; D=H-2*t*r; Dp=2*(r-t)
    g=3*r/H; gp=3*(a*a*t*t-r*r)/(H*H)
    T=(6*r*r+3*a*a*t*t)/(H*H)
    Tp=12*r/(H*H)-4*r*T/H
    A=2*I*(H-z*t*t)+j*t*(Dp-2*D*g)
    Ap=4*I*r+j*t*(2-2*Dp*g-2*D*gp)
    S=q+j*(D*T-Dp*g)+2*I*z*t*g
    Sp=j*(Dp*T+D*Tp-2*g-Dp*gp)+2*I*z*t*gp
    assert abs(A)>0
    W=S/A
    return H,D,Dp,W,(Sp-W*Ap)/A
sup=B(0); length=B(0); inf=B(20); mu=B(20)
def check(X,Y,F):
    global sup,inf,mu
    den=X-j*Y
    assert den>0
    u=(j*F/den).upper()
    assert u<V
    sup=max(sup,u); inf=min(inf,X.lower()); mu=min(mu,den.lower())
def spiral(e,ds,near=False):
    global length
    r=rp+e; H,D,Dp,w,wp=scaled(r,1)
    dr=(1+I)*e; b=(1+I)/(r-rm)
    X=-(2*I*(H-z)*b).real;Y=(Dp*b-4*r*dr/H).real
    check(X,Y,abs(dr)*abs(H)*((abs(w)+V/abs(H))**2+abs(wp)))
    if near:
        assert abs(H)>3
        length+=(2*B(2).sqrt()*B(-26).exp()/3).upper()
    else: length+=(ds*abs(dr)/abs(H)).upper()
delta=2*B(-26).exp()
small=box(-delta,delta)
spiral(C(small,small),0,True)
n=1040
for i in range(-n,0):
    s=box(i,i+1)*26/n
    spiral(2*C(s,s).exp(),B(26)/n)
# r=rp+2+(1+i)s. t=1/(1+s), with t=0 included. |ds|=dt/t^2.
n=1024
for i in range(n):
    t=box(i,i+1)/n; dr=1+I; R=t*(rp+2)+(1-t)*dr
    H,D,Dp,W,Wp=scaled(R,t)
    X=-(2*I*(H-z*t*t)*dr/D).real;Y=(t*dr*(Dp/D-4*R/H)).real
    check(X,Y,abs(dr)*abs(H)*(t*t*(abs(W)+V/abs(H))**2+t*abs(Wp)))
    length+=(abs(dr)/abs(H)/n).upper()
# The integral of w1 may be moved back to the real axis (see the exterior transmission section).
top=(1/rp).upper(); J=B(0); n=1200
for i in range(n):
    t=box(i,i+1)*top/n
    W=scaled(C(1),t)[3]
    J+=(max(B(0),W.real.upper())*top/n).upper()
logF=(sup*length+J).upper()
G=((-2*logF).exp()/(1+B(1)/(16*48**2))).lower()
print('bits',ctx.prec,'spiral 1040 + endpoint, ray 1024, real integral 1200')
for k,x in [('X lower',inf),('X-jY lower',mu),('barrier upper',sup),('length upper',length),('real integral upper',J),('logF upper',logF),('Gamma lower',G)]:print(k,x.str(23))
assert J<B(4646231)/10**9 and sup<B(1965868)/10**9 and length<B(7201697)/10**7
assert G>B(9879)/10000 and logF<B(6062)/10**6
print('PASS')
