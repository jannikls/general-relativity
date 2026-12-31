"""Direct quartic-invariant and time-function test over a closed modulus interval.
Clear normalizations before the substitution to the closed angular chart.
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq_mpoly_ctx, fmpq
ctx=fmpq_mpoly_ctx.get(("X","Y","t"))
X,Y,t=ctx.gens()
one=ctx.constant(1)
def quartic(v,k,l,u):
    return v*l**3+3*k*k*l*l/4-2*u*k**3-3*v*k*l*u-v*v*u*u
def skew(a,b):
    v,k,l,u=a; V,K,L,U=b
    return v*U-u*V+3*(k*L-l*K)/2
A=3*t*t-2; B=6*t; R=A*A+B*B
h=[B,t*B-A,2*t*A-(t*t-1)*B,((t**3-3*t)*B-(3*t*t-1)*A)/2]
g=[one,one,-one,one/2]; f=[-one,one,one,one/2]
theta=skew(h,g)
assert skew(g,f)==4 and skew(h,f)==-theta and theta==(3*t**4-4)/2
assert quartic(*h)==R**2
def grad(G): return quartic(*(a+X*b for a,b in zip(h,G))).derivative(0).subs({0:0})
U=9*t**4+24*t*t+4; V=3*t**5+16*t**3+12*t
assert grad(g)==R*(U-V) and grad(f)==R*(U+V) and U==R
F=V**2-U**2-4*theta**2
assert F==9*t**10+6*t**8-104*t**6-240*t**4-48*t**2-32
print("I4=R², <g,f>=4, phase, bubble sign, mass gradients, crossing polynomial PASS")
for c in [fmpq(19,10),2]:
    print("t",c,"kappa",1+F.subs({2:c})/(4*theta.subs({2:c})**2))
def positive(p,name):
    # Homogeneous power basis on Y=(1+y)/2 and T=10t-19, both closed unit intervals
    # y=(Y-1)/(Y+1), t=(20T+19)/(10+10T). Use exact fmpq polynomials.
    _,n,m=p.degrees()
    L=[(Y-1)**j*(Y+1)**(n-j) for j in range(n+1)]
    H=[(20*t+19)**j*(10+10*t)**(m-j) for j in range(m+1)]
    w=sum((a*X**i*L[j]*H[k] for (i,j,k),a in p.to_dict().items()),ctx.constant(0))
    cs=w.to_dict()
    assert min(cs.values())>0,(name,min(cs.values()))
    # Include the faces at both infinities and X=0, allowing only the two GH corners.
    for j in [0,n]:
        for k in [0,m]:
            if name=='I4':
                assert (1,j,k) in cs and (0,1,k) in cs
            else: assert (0,j,k) in cs, (name,j,k)
    print(name,"positive coefficients",len(cs),"minimum",min(cs.values()),"degrees",w.degrees())
positive(theta,"theta0")
positive(F.derivative(2),"F'")
x=1+X; y=Y; S=x*x-y*y
H=[a*S+theta*(b*(x+y)+c*(x-y))/2 for a,b,c in zip(h,g,f)]
v,k,l,u=H
Z=v*l+k*k; I=quartic(*H)
T=(x+1)*I-theta**4*S*S*(1-y*y)*X
# Factor all coordinate zeros before the compactification.
for name,p in [('ZV',Z),('I4',I),('time',T)]:
    power=0
    while True:
        r,s=divmod(p,S)
        if s!=0:break
        p=r;power+=1
    print(name,"cancelled S^",power)
    positive(p,name)
