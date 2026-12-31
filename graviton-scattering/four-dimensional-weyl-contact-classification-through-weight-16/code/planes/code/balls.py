"""Redundant ball checks. Requires python-flint. Numerical inclusions are not identities."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import flint,glob,json,platform,sys
from flint import ctx,arb,acb,arb_mat,fmpq
ctx.threads=1
print("python-flint",flint.__version__)
def check(z,err):
    assert z.contains(0) and abs(z).upper()<err,z
def go(bits):
    ctx.prec=bits;err=arb(2)**(-(bits-60))
    count=0
    for i in range(-4,5):
        for j in range(-4,5):
            if i==j==0:continue
            for n in [-11,-1,1,7]:
                P=acb(arb(i)/7,arb(j)/9)
                Z=acb(arb(3-j)/11,arb(i+7)/13)
                k=arb(n)/5
                t=P**2*Z*k/P.conjugate()
                x=abs(P)**2*abs(Z)**2*k**2
                z=P**3*Z**2*Z.conjugate()*k**3
                a=1+x;b=1-x+x*x
                assert a>0 and b>0
                check(a*b-abs(z)**2-1,err)
                check(abs(t)**2+1-a,err)
                check((1-x)**2+abs(t)**2-b,err)
                check(-t*(1-x)+t-z,err)
                check(-abs(t)**2-(1-x)+1,err)
                u=acb(arb(3)/5,arb(4)/5)
                rot=(P*u)**2*(Z*u)*k/(P*u).conjugate()
                check(rot-u**4*t,err)
                h=P/Z
                check((-P)/(-Z)-h,err)
                assert abs(2*h)>0
                check(2*abs(1/Z)**2-2/(abs(Z)**2),err)
                assert 2/abs(Z)**2>0
                count+=1
    print('bits',bits,'norm, frame, determinant, charge, beta and mixed jet tests',count,'residual < 2^',60-bits)
    for i in range(256):
        x=arb(fmpq(2*i+1,32),fmpq(1,32))
        assert 1+x>0 and (x-arb(1)/2)**2+arb(3)/4>0
    print('positive pivots via square on 256 intervals [0,16]')
    tests=0;worst=bits
    for fn in sorted(glob.glob('m*.json')):
        d=json.load(open(fn))
        for name in ['generic','growth','legacy']:
            if not d.get(name,{}).get('det'): continue
            rows=d[name]['rows'];exact=int(d[name]['det'])
            M=arb_mat([[arb(str(v)) for v in row] for row in rows])
            det=M.det()
            assert not det.contains(0) and (det-arb(str(exact))).contains(0)
            worst=min(worst,det.rel_accuracy_bits());tests+=1
    assert tests==98 and count==320
    print('square witnesses incl. legacy',tests,'all exclude 0 and overlap integer determinants, min relative bits',worst)
    print('controls', [1-(arb(1)/10*k)**2>0 for k in (5,20)])
    assert 1-(arb(1)/10*5)**2>0 and 1-(arb(1)/10*20)**2<0
for b in (256,512):go(b)
print('COMPLETE')
