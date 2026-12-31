from flint import arb as A,ctx
ctx.prec=150
d=A('.313').union(A('.316'))
pi=A.pi()
# Uniform leading-phase penalty with no cancellation assumed in bounding |I| beyond the sign.
for N in (200,1000):
    dx=A(6)/N
    price=0
    base=0
    for i in range(N):
        x=dx*A(i).union(A(i+1))
        c=x.cosh()
        F=(A('1.1')+45/c**2+(d*c)**2).sqrt()
        J=8/d/c*x.tanh()-4*d*x.sinh()
        price+=dx*J*J/(8*F**3)
        base+=dx*(F-d*x.exp()/2)
    extra=4*A(-6).exp()/A('.313')
    # Beyond 6, 8/d sech x tanh x <= 4 d sinh x since cosh^2 x >= 2/d^2.
    assert A(6).cosh()**2>2/d**2
    ceiling=A(45).sqrt()*pi/2+A('.316')/2+A('1.1')*pi/(4*A('.313'))
    print(N,'cost',price.upper(),'beyond',extra,'base',ceiling,'total',(ceiling+price+extra).upper())
    print('exponent margin',(2*pi/A('.315')+4*pi-2*(ceiling+price+extra)).lower())
# Analytic alternative in the patch uses exactly one split.
left=8*(4-A(4).atan())/(A('.314')**2*45*A(45).sqrt())
right=4/(A('.313')*(4+A(17).sqrt()))
assert 17*A('.315')*A('.316')<4 and 17*A('.314')*A('.313')>1
print('two-piece proof',left,right,ceiling+left+right,2*pi/A('.315')+4*pi-32)
assert left<A('.73') and right<A('1.58') and ceiling<A('13.5') and 2*pi/A('.315')+4*pi>32
