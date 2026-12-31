"""Local algebra and a separate real-x quadrature for the largest changed rate."""
from flint import arb as A,acb as C,ctx
import sympy as sp
from fractions import Fraction as Q
import sys
def verify(claim,what):
    if not claim:raise ArithmeticError(what)
def algebra():
    I=sp.I
    z,r,k,p,t,u,v=sp.symbols('z r k p t u v')
    # z=Z, r=sqrt(M), k=kappa^2. Transform the original equation
    # directly to the w equation, THEN remove the first derivative.
    b2=2*z*(1-2*k*z)
    bprime=1-4*k*z
    P=t+p*z+z*z
    # w equation: S'' + (B/b) S' + A S = 0
    B=-bprime+2*(-1+4*k*z+I*r*r*P)
    D=2*r*(r**3/2-3*I*r*(z+p/2))
    value=D-(sp.diff(B,z)-B*bprime/b2)/2-B*B/(4*b2)
    fp=p+2*z-bprime*P/b2
    ideal=r**4*(1+P**2/b2)-4*I*r*r*fp+9*k-sp.Rational(15,4)/b2
    verify(sp.cancel(value-ideal)==0,'Liouville')
    # Imaginary contribution from logarithms.
    residues=sp.residue(P/b2,z,0)+sp.residue(P/b2,z,1/(2*k))
    verify(sp.cancel(-2*residues-p/(2*k)-1/(4*k*k))==0,'winding')
    f,g,d,x,y,u,v=sp.symbols('f g d x y u v',real=True)
    b=1+f*f+g*g-d
    # Mean of the two squared Hermitian off-diagonal entries before normalization.
    m=(2*g*g-d-x)**2+(2*f*g+y)**2+u**2+v**2
    verify(sp.expand(4*g*g*b-m-(4*g*g*(1+x)-4*g*f*y-(d+x)**2-y*y-u*u-v*v))==0,'tangent')
    print('PASS symbolic Liouville potential (-4i), residues, averaged tangent')
def tails():
    pi=A.pi(); ex=A(1).exp()
    d=A(35)/37;a=A(12)/37
    verify(2/((1+d)*d)>A('1.0282') and A('8.99')<d/a**2<9,'old constants')
    verify((4*A('.189')-24/d/37)*pi>A('.2') and 1/pi<1-(-A('.4')).exp(),'trace')
    verify(A(43000)**2>1200**3 and (43000*(A('.189')*d).sqrt()).sqrt()>130,'energy cut')
    H=A(133)/1000
    verify(8*d*H>1 and 8*H**2+4*H/130+A(23)/(4*130**2)<A('.19'),'barrier')
    verify(A(31)/4+12*a+a*a+(15+a*a)/2<20,'IR degree charge')
    for b,w,k in [(A('.9'),H,A('1.2')),(A('.98'),A(1)/69,A(1))]:
        exponent=(6*pi+1)*w+2*b*(ex*w/(4*b)).log()
        print('adverse exponential slope',exponent.str(12))
        verify(exponent< -k,'decay')
    verify(a*ex*(2+8*a/4800+A(1)/4800)/4<1,'IR heat')
    verify(2/((1+d)*d)+24/(35*A(30))<A('1.11') and 30-24/A(35)>A('.97')*30,'high u')
    # Geometric remainders for the first two grids and analytic integrals for u>=30.
    energy=2*9*43100*((-A(156)).exp()+(-A(204)).exp())
    ir=9600*(-A(69)).exp()
    late=A(0)
    for count,slope,shift in [(1,'5',0),(2,'2.7',204),(2,'42',0)]:
        s=A(slope)
        # Exact integral of u^3 e^(-s u) on [30,infinity).
        late+=100*count*(-30*s-shift).exp()*(27000/s+2700/s**2+180/s**3+6/s**4)
    print('tail upper bounds',*(v.str(14) for v in (energy,ir,late)))
    verify(energy<A('1e-46') and ir<A('1e-23') and late<A('1e-40'),'tails')
    # large-c comparison with a simpler variance bound <=1 by monotone hazard
    z=A(10);nu=A(9)/10
    q=z.hypgeom_1f1(-nu,1);der=-nu*z.hypgeom_1f1(1-nu,2)
    verify(q<0 and der/q>A(1)/2,'Neumann')
    delta=A(1)/80
    mean=1-4*delta-12*delta**3
    gap=(1-5*delta)*14/5-1-(6-mean)*delta
    err=(((A(1)/200+A('.4732')/40000)/2)/80).sqrt()*(1+(7+A(6)/40)/(2*gap))
    print('alternative angular lower Qhat, upper Qhat, lower ghat, gap',*(v.str(14) for v in (5-1/(80*gap),6-mean,(1-err)**2,gap)))
    verify(gap>A('1.5618') and 5-1/(80*gap)>A('4.9907') and 6-mean<A('5.0512') and (1-err)**2>A('.9603'),'angular')
def moving():
    # Entire base-table (15,0,10) at H=.85, across the FULL kappa range.
    # Work in fixed x throughout. Integrate to Xmin and bound the whole
    # uncertain last interval by width times the negative part.
    pi=A.pi()
    k0,k1=[A(100)**(A(i)/33-1) for i in [14,15]]
    tau=(A(13)/40).union(A(73)/200);m=A(0).union(A(17)/1000)
    rho=A(0).union(4*k1*k1*(A(73)/200+24*A(17)/37000))
    def split(x,l,h,depth=0):
        k=l.union(h)
        b=density(x,k)
        if b is not None and b.is_finite() and (x<4 or b>-A('.1')):return b
        if depth==8:
            verify(b is not None and b.is_finite(),('frame',x))
            return b
        mid=(l+h)/2
        return min(split(x,l,mid,depth+1),split(x,mid,h,depth+1))
    def density(x,k):
        w=C(x,A(17)/20);b=(2*k*w).sin()/(2*k);z=(k*w).sin()**2/(2*k*k)
        if x<5:
            def sc(v):
                verify(abs(v)<1,"sinc domain")
                # Through degree ten. The absolute tail for |v|<1 is < 2/13!
                term=C(1);total=C(1)
                for n in range(1,6):
                    term*=-v*v/(2*n*(2*n+1));total+=term
                pad=A(0,A(2)/6227020800)
                return total+C(pad,pad)
            b=w*sc(2*k*w);z=(w*sc(k*w))**2/2
        f=(tau+z*(rho+z))/b
        j=rho+2*z-(2*k*w).cos()*f/b
        h=m*m*(9*k*k-15/(4*b*b))
        F,G=f.real,f.imag;L=1+abs(f)**2;e=2*G*G/L
        if not e<2:e=A(1,1)
        B=L-e if L>3 else ((1+F*F)**2+2*(F*G)**2+G**4)/L
        if not B>0:return None
        a=(F*j.real+G*j.imag)*(1+e/L)-2*G*j.imag/L
        v=(a*m)**2/B
        # Direct Hermitian eigenvalues for small G. Otherwise use the tangent.
        if G>A('.45'):
            return ((G*(1+h.real)-F*h.imag-(abs(e+h)**2+16*(m*abs(j))**2+v)/(4*G))/B).lower()
        res=2*G
        for sign in (-1,1):
            delta=C(2*G*G-e,-2*F*G)-h-sign*C(0,4)*m*j
            res-=((abs(delta)**2+v)/B).upper().sqrt()/2
        return res.lower()
    best=A(99)
    for i in range(8):
        l=k0+(k1-k0)*i/8;h=l+(k1-k0)/8;k=l.union(h)
        # Uniform mesh step 1/300 through 4, then 1/90. For the uncertain final
        # section take no positive credit, charge each possible negative in full.
        x0=pi/(2*h);x1=pi/(2*l)
        value=pi*tau.lower()
        for start,end,n,partial in [(A(0),A(4),1200,False),(A(4),x0,1700,False),(x0,x1,48,True)]:
            dx=(end-start)/n
            values=A(0)
            for s in range(n):
                b=split((start+s*dx).union(start+(s+1)*dx),l,h)
                values+=min(A(0),b) if partial else b
            value+=values*dx
            if i==0:print("range",float(start),float(end),"contribution",float(values*dx))
        best=min(best,value.lower())
        print("k subinterval",i,"bound",float(value.lower()))
    print('independent fixed-x bound for (15,0,10)',best.str(14),flush=True)
    verify(best>A('1.045126'),'rate')
algebra()
for prec in (256,512):
    ctx.prec=prec;print('bits',prec);tails();moving()
print('PASS')
