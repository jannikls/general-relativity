"""Independent interval checks using direct S.4/S.10 coefficients and Pauli vectors."""
from flint import arb as R,acb as C,ctx
import os,itertools
ctx.prec=352
ctx.threads=1
I=C(0,1)
mins={}
def pos(tag,value):
    assert value>0,(tag,value,box,idx)
    if tag not in mins or value.lower()<mins[tag]: mins[tag]=value.lower()
def cell(i,N):
    return R(i).union(R(i+1))/N
def test(box):
    global idx
    i,j,k0=box
    x=(21+cell(i,16))/100
    a=(20+cell(k0,16))/100
    d=3*cell(j,64)/100
    c=1+d
    l=x+1+c
    h=1/(1+x+x*x+c*l+a*a)
    q=h*x*c*l-a*a
    Q=q.sqrt()
    M=h*(x+1)*(x+c)*(1+c)/2
    b=M*M-q*(1-h*a*a)
    k=(b*b+4*h*a*a*q*q).sqrt()
    e=2*q*a*a/(k+b)
    O=lambda r:a*(1+h*a*a)/(r*r+a*a)
    K=lambda r:h*(r-x)*(r+l)
    P=lambda r:r*r-e
    R0=(c+1)/2
    def coeff(t,p,dt):
        r=1+d*t
        W=dt/p/K(r).sqrt() if p!=None else None
        U=(M*e-q*r)/(Q*P(r))
        T=3*M/(2*Q)+3*U
        B=d*dt*(3*(1/(r-x)+1/(r+l))/4-3*r/P(r))
        return r,W,U,T,B
    if j==0:
        U0=(M*e-q)/(Q*(1-e))
        T0=3*M/(2*Q)+3*U0
        g0=-2*Q*(M-q)*O(R0)/k
        for L in (R('-1.73'),R('2.27')):
            pos('gauss',(L+U0)**2-T0**2-R('2.45')*K(1))
        pos('gauss',g0*g0/K(1)+4*(O(R0)/K(1))**2-R('.45'))
        pos('gauss',R('.12')*K(1)-abs(6*O(R0)+2*g0*T0))
    n=0
    for idx,side,sg in itertools.product((0,1,53,134,241,319,420,563,639,640),(-1,1),(-1,1)):
        B=1+sg*I*R('.9')
        z=(-6*B*cell(idx,640)).exp() if idx!=640 else C(R(0,'0.0025'),R(0,'0.0025'))
        t=1/(1+z*z) if side==1 else z*z/(1+z*z)
        p=z/(1+z*z)
        dot=B*p*p
        r,_,U,T,corr=coeff(t,None,dot)
        W=B*p/K(r).sqrt()
        C0=3*B*(1-2*t)/4+corr
        F=B*(r*r+a*a)/K(r)+2*q*(a*a+e)*d*d*dot/(k*P(r))
        G=2*Q*(M*r-q)*(a*a+e)*d*W/(k*P(r))
        f=O(R0)*(B*(t-R('.5'))*(r+R0)/K(r)-2*q*P(R0)*d*dot/(k*P(r)))
        g=-2*Q*(M*r-q)*O(R0)*P(R0)*W/(k*P(r))
        vx=sg*F.imag-abs(G.imag)
        pos('spiral',vx)
        pos('spiral',F.real-abs(G.real)-R('.0201')*abs(W.real)-vx)
        pos('spiral',R('.45')*vx-abs(W.imag))
        pos('spiral',R('.35')*vx-abs(f.imag)-abs(g.imag))
        pos('spiral',R('1.25')*vx-abs(C0.real)-abs((T*W).real)-abs((U*W).imag))
        n+=1
    # Compute both halves directly. Do not use the reflection shortcut.
    for idx in (0,1,60,128,203,255,256,388,470,510,511,512,575,730,822,999,1023):
      for sub in range(16):
        z=C(R.pi()*cell(16*idx+sub,8192),R('2.35'))
        t=(1-z.cos())/2
        p=z.sin()/2
        r,_,U,T,corr=coeff(t,None,p)
        W=1/K(r).sqrt()
        C0=3*z.cos()/(4*p)+corr
        pos('slope',W.real-abs(W.imag))
        gain=(R('1.807')+18*(a*a-R('.04'))+130*(a*a-R('.04'))**2+2*(R('.22')-x)).sqrt()-R('1.344')
        for end,t0,other in [(R(1),0,c),(c,1,R(1))]:
            f=O(end)*((t-t0)*(r+end)/(p*K(r))-2*q*P(end)*d*p/(k*P(r)))
            g=2*Q*(M*r-q)*O(end)*P(end)*W/(k*P(r))
            for sign,eps in itertools.product((-1,1),repeat=2):
                for m,tilt,L,H in [(0,R(0),R('1.83' if sign<0 else '2.63'),1),
                                (1,R('.40'),R('1.74')+gain if sign<0 else R('2.45'),1),
                                (2,R('.70'),R('2.27')+R('.9')*gain,1),(1,R('.70'),R('.65'),0)]:
                    A=[H*I*T*W-eps*m*g,(sign*L+H*U)*W,H*C0+I*eps*m*f]
                    a1,a2=-eps*tilt,sign
                    trace=a1*A[0].real+a2*A[1].real
                    drift=m*O(end)*(1+c)/K(other)
                    # Pauli vector S x n - drift*n, using the original entries
                    vec=[-a2*A[2].imag-drift*a1,a1*A[2].imag-drift*a2,a2*A[0].imag-a1*A[1].imag]
                    pos('trace',trace)
                    pos('loop' if H else 'increment',trace*trace-sum(v*v for v in vec))
        n+=1
    return n
total=0
for box in list(itertools.product([0,15],[0,63],[0,15]))+[(7,31,8),(2,55,14),(12,23,3)]:
    total+=test(box)
print('direct path boxes including conjugate/second-half tests',total)
for k,v in sorted(mins.items()): print(k,v.str(14))
print('CELLS-OK')
