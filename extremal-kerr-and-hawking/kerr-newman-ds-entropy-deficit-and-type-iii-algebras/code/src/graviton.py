if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
"""Independent s=-2, m=2 check. Direct Teukolsky R, no phase extraction at
ordinary steps, Frobenius angular continued fraction. Numerical convergence
experiment. Balls include arithmetic errors, not infinite-series tails."""
from flint import acb_poly as Poly, acb, arb, ctx

def run(bits, depth, order, match, far):
    ctx.prec=bits
    w=arb(3)/4
    a=arb(99)/100
    c=w*a
    i=acb(0,1)
    b=(1-a**2).sqrt()
    outer=1+b
    # S=u^2 exp(2 c u) F(u), u=(1+cos theta)/2. Backward minimal
    # solution for f_n/f_{n-1}, truncated with ratio 0 at n=depth+1.
    def residual(A):
        j=arb(0)
        base=A-4+c*c+6*c
        for n in range(depth,0,-1):
            j=4*c*n/((n+1)*(n+5)*j+base+n*(4*c-5-n))
        return 5*j+base
    lo,hi=arb(0),arb(3)
    if not residual(lo)<0<residual(hi): raise ArithmeticError('bracket')
    for _ in range(bits-32):
        mid=(lo+hi)/2
        y=residual(mid)
        if y>0:hi=mid
        elif y<0:lo=mid
        else:raise ArithmeticError('ambiguous')
    A=lo+arb(0,hi-lo)
    lam=A+c*c-4*c
    print('bits depth order R Nfar',bits,depth,order,match,far,'A',A.str(47),'lambda',lam.str(47))
    # Multiply the radial equation by Delta. P R'' + Q R' + V R = 0.
    def operator(r,horizon=False):
        X=Poly([r,1])
        delta=Poly([0,2*b,1]) if horizon else X**2-2*X+a**2
        kin=(X**2+a**2)*w-2*a
        d=delta.derivative()
        return delta**2,-delta*d,kin**2+2*i*d*kin-(8*i*w*X+lam)*delta
    def coeff(poly,j):
        return poly[j] if 0<=j<=poly.degree() else acb(0)
    # Row displacement j acting on z^p
    def table(r,horizon):
        P,Q,V=operator(r,horizon)
        return [(coeff(P,j+2),coeff(Q,j+1),coeff(V,j)) for j in range(-2,5)]
    def val(row,p):
        u,v,t=row
        return (u*(p-1)+v)*p+t
    power=2-i*(2*outer*w-2*a)/(2*b)
    rows=table(outer,True)
    if not val(rows[2],power).contains(0):raise ArithmeticError('indicial equation')
    co=[acb(1)]
    for n in range(1,order+1):
        z=sum(val(rows[j+2],power+n-j)*co[n-j] for j in range(1,min(4,n)+1))
        co.append(-z/val(rows[2],power+n))
    def evaluate(co,h,p):
        # omit common h^p at horizon, cancels from reflection ratio
        f=g=acb(0)
        for k in reversed(range(len(co))):
            g=g*h+co[k]*(k+p)
            f=f*h+co[k]
        return f,g/h
    h=b/5
    R,dR=evaluate(co,h,power)
    r=outer+h
    target=arb(match)
    steps=0
    while r<target:
        h=min((r-outer)/10,arb(1)/2,target-r)
        rows=table(r,False)
        def advance(f,g):
            co=[acb(f),acb(g)]
            for n in range(order-1):
                tot=sum(val(rows[j+2],n-j)*co[n-j] for j in range(-1,min(n,4)+1))
                co.append(-tot/((n+2)*(n+1)*rows[0][0]))
            return evaluate(co,h,0)
        y,dy=advance(1,0)
        z,dz=advance(0,1)
        R,dR=y*R+z*dR,dy*R+dz*dR
        steps+=1
        r+=h
    if not r.contains(target):raise ArithmeticError('match')
    # Far solutions exp(d*r) r^nu sum b_j/r^j. Build shifted differential
    # operator by conjugation with exp(d*r), powers extend from -2 to +3.
    P,Q,V=operator(arb(0))
    def wave(sign):
        d=i*w*sign
        nu=1+2*sign+2*d
        U=Q+2*d*P
        W=V+d*Q+d*d*P
        def term(j,p):
            return coeff(P,2+j)*p*(p-1)+coeff(U,1+j)*p+coeff(W,j)
        if not (coeff(W,4).contains(0) and term(3,nu).contains(0)):
            raise ArithmeticError('asymptotic exponent')
        co=[acb(1)]
        for n in range(1,far+1):
            tot=sum(co[n-k]*term(3-k,nu-n+k) for k in range(1,min(n,5)+1))
            co.append(-tot/term(3,nu-n))
        amp=sum(v/target**j for j,v in enumerate(co))
        der=sum(v*(nu-j)/target**(j+1) for j,v in enumerate(co))
        # Unit-modulus Coulomb and linear phases omitted after differentiation.
        q=target**(1+2*sign)
        print('far sign',sign,'last modulus',abs(co[-1]/target**far).str(7))
        return (R*(der+d*amp)-dR*amp)*q
    reflection=abs(wave(-1)/wave(1))**2
    z=c*(2-c)
    # Expanded Starobinsky normalization
    star=(lam*(lam+2))**2+8*lam*(5*lam+6)*z+96*lam*c**2+144*(w*w+z*z)
    G=1-reflection*star/(256*w**8)
    x=4*arb.pi()*(outer*w-a)/b
    n=(-G)/(1-x.exp())
    gen=(1+n).log()+n*((1+1/n).log()-x)
    print('steps',steps,'C',star.str(32),'reflection modulus squared',reflection.str(38))
    print('Gamma',G.str(42),'x',x.str(29),'n',n.str(32),'F',gen.str(42),flush=True)
    if not (G<0 and gen>0 and G.rad()<arb('1e-25')):raise ArithmeticError('resolution')
    return G,gen
data=[run(*p) for p in [(512,64,76,53,60),(640,88,100,72,86),(768,108,124,91,112)]]
for vals in zip(*data):
    if not max(abs(v-vals[-1]) for v in vals)<arb('1e-22'):raise ArithmeticError('drift')
print('Convergence check passed. Finite truncations only.')
