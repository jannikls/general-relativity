"""Separate validated solve in w, exact polynomial construction, half-ratio tails."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import flint
from flint import ctx,arb as Ball,arb_poly as Poly,fmpq as Q
ctx.threads=1
import sys
ctx.prec=int(sys.argv[1]) if len(sys.argv)>1 else 384
assert ctx.prec in (384,448)
N=300 if ctx.prec==384 else 340
def need(test,*args):
    if not test: raise ArithmeticError(args)
print(flint.__version__,flint.__FLINT_VERSION__,ctx.prec,N)
lo=Q(2190401005084600412788997540353285474651406372,10**46)
hi=lo+Q(1,10**46)
rounded=Q(2190401005084600412788997540353285474651,10**40)
for v in [lo,hi]: need(2*10**40*abs(v-rounded)<1)
def step(x,h,w,d,u):
    global largest,steps
    # local expansion in t, r=x+h*t. Solve D²(P w')'+(6-u r²D²)w=0.
    r=Poly([x,h])
    D2=(4*r-3)**2
    A=D2*r*(r-1)
    B=D2*(2*r-1)*h
    C=(6-u*D2*r**2)*h**2
    s=int(x==1)
    if s: need(A[0]==0 and A[1]==B[0]==h and h>0)
    else: need(A[0]>0)
    L=6-s
    def coeff(p,i): return p[i] if i>=0 else Ball(0)
    rows=[(coeff(A,i),coeff(B,i-1),coeff(C,i-2)) for i in range(1+s,7)]
    bound=sum((abs(a)+abs(b)/(N+1)+abs(c)/(N*(N+1)))*2**j for j,(a,b,c) in enumerate(rows,1))/abs(A[s])
    need(bound<1,x,h,bound)
    if bound.upper()>largest: largest=bound.upper()
    z=[w] if s else [w,d*h]
    for n in range(len(z),N+1):
        tot=Ball(0)
        for j,(a,b,c) in enumerate(rows,1):
            m=n-j
            if m<0: break
            tot+=((a*(m-1)+b)*m+c)*z[m]
        z.append(-tot/(n*(n-1+s)*A[s]))
    if s: need((z[1]/h-(u-6)*w).contains(0))
    # |z[N-i]| <= E 2^i for i=0,...,L-1. Bound both tails at t=1.
    E=sum(abs(z[N-i])/2**i for i in range(L)).upper()
    val=z[-1]; grad=Ball(0)
    for zj in z[-2::-1]:
        grad+=val
        val+=zj
    steps+=1
    return val+Ball(0,E),(grad+Ball(0,(N+2)*E))/h
def march(mesh,w,d,u):
    for pt,en in zip(mesh,mesh[1:]):
        w,d=step(pt,en-pt,w,d,u)
    need(w>0,w)
    return w,d
mesh=[Ball(1)]+[1+Ball(2)**i*(16+j)/16 for i in range(-6,6) for j in range(16)]+list(map(Ball,range(65,98,4)))
idx=mesh.index(Ball(3))
print('mesh',len(mesh)-1,'steps, match 3, outer 97')
steps=0; largest=Ball(0)
def evaluate(v,sign):
    u=Ball(16*v*v)
    need(u>Ball(76)/100 and u<Ball(78)/100)
    w,d=march(mesh[:idx+1],Ball(1),None,u)
    for slope in [Ball(3)/4,Ball(5)/4]:
        W,D=march(mesh[idx:][::-1],Ball(1),-slope,u)
        det=d*W-w*D
        need(sign*det>0)
        print('x',Ball(v).str(66),'p',slope.str(5),'det',det.str(24),'difference',(det/(w*W)).str(32),flush=True)
    return det/(w*W)
v0=evaluate(lo,-1)
v1=evaluate(hi,1)
# Interpolation only selects tighter candidate endpoints. Certify these again.
i=int(((-10**12*v0/(v1-v0)).mid()).floor().unique_fmpz())
need(0<i<10**12)
evaluate(lo+Q(i,10**58),-1)
evaluate(lo+Q(i+1,10**58),1)
print('steps',steps,'largest weighted bound',largest,'tighter lower numerator',lo*10**58+i,'denominator 10^58')
print('PASS')
