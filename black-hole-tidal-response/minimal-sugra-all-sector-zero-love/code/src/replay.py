"""One serial thread. Rerun as separate processes for each precision."""
if not __debug__:
    raise SystemExit("Disable Python optimization (-O, -OO or PYTHONOPTIMIZE) for these checks.")
import sys,flint,json,platform
from moments import *
ctx.threads=1
ctx.prec=int(sys.argv[1])
print(platform.machine(),flint.__version__,ctx.prec,ctx.threads,flush=True)
def zero(z):assert z.is_finite() and z.contains(0) and z.rad()<arb(2)**(-ctx.prec+45),z
def even(l,m,data):
    # Recompute 2 S Y times the PDE in the quotient S^2=x^2+y^2-1
    out={};top={}
    def emit(i,j,k,c):
        if not c:return
        if k==2:
            emit(i+2,j,0,c);emit(i,j+2,0,c);emit(i,j,0,-c)
        else:add(out,(i,j,k),arb(c))
    def bulk(i,j,k,c):
        emit(i,j,k,2*c);emit(i,j+2,k,-2*c)
    for i,j,k,c in data:
        assert (i+k)%2==l%2 and i+k<=l and k<=1
        if i+k==l:add(top,j,arb(c))
        bulk(i,j,k+1,c*(i*(i+1)-j*(j+1)))
        bulk(i-2,j,k+1,-c*i*(i-1));bulk(i,j-2,k+1,c*j*(j-1))
        if k:
            bulk(i+2,j,0,2*c*(1+i));bulk(i,j+2,0,-2*c*(1+j))
            bulk(i,j,0,2*c*(j-i))
        emit(i,j,k+1,-m*m*c);emit(i+1,j,k,-m*m*c)
    assert top[l]!=0 and all(z.is_zero() for z in out.values())
    print((l,m),'exact coefficient residual zero, parity K=0')
cases=[json.loads(line) for line in open('even.jsonl')]
assert [(l,m) for l,m,_ in cases]==[(2,0),(3,0),(2,2),(3,2),(4,2),(4,4)]
for v in cases:even(*v)
def bw(t):
    t=arb(t)
    h=[1,t,arb(1)/3,-t/2-t**3]
    g=[1,1,-1,arb(1)/2];f=[-1,1,1,arb(1)/2]
    pair=lambda a,b:a[0]*b[3]-a[3]*b[0]+arb(3)/2*(a[1]*b[2]-a[2]*b[1])
    d=pair(g,f)/pair(h,g)
    zero(pair(h,g)+pair(h,f))
    # quartic directional derivative via polynomial coefficients
    def mass(G):
        V,K,L,N=[flint.arb_poly([a,b]) for a,b in zip(h,G)]
        I=V*L**3+K**2*L**2*(arb(3)/4)-2*N*K**3-3*V*K*L*N-V**2*N**2
        return I[1]/(4*I[0])
    M=mass(g)+mass(f)
    dd=-d**3/4
    k=(M*d*dd/2)/(2*M**5)
    zero(mass(h)-1);zero(d/M-4*(3*t*t+1)/(9*t*t*(t*t-1)))
    zero(k+(d/M)**4/16);zero(k+(M*d**2/4/M**3)**2)
    print('t',t,'d/M',(d/M).str(25),'k_mid',k.str(27))
for t in [Q(5,4),2,3]:bw(t)
# GH metric coframe, nontrivial shifts and both signs of V. Invert directly.
for N in (1,2,7,23):
    for sign in (-1,1):
        V=sign*(1+sum((arb(i*i+5).sqrt()**-1 for i in range(1,N+1)),arb(0)))
        Z=V+1/V
        B=arb_mat([[1,2,3,-4,5],[0,1,7,-1,3],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1]])
        g=B.transpose()*arb_mat([[( [-1/Z**2,Z/V,Z*V,Z*V,Z*V][i] if i==j else 0) for i in range(5)] for j in range(5)])*B
        inv=g.inv();sqrtg=(-g.det()).sqrt()
        for i in range(2,5):
            for j in range(2,5):zero(sqrtg*inv[i,j]-int(i==j))
print('GH scalar density identity samples PASS')
for i in [(1,1),(2,1),(3,3),(3,1)]:
    lo,hi=odd(*i,7)
    assert (hi<0 if i==(2,1) else lo>0) and hi-lo<arb('1e-19') and hi>=lo
print('PASS')
