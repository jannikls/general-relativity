"""Fresh numerical mutants with independent unchanged controls and specific residual tests."""
from pathlib import Path
import hashlib,inspect,json,contextlib,io
import waves,finite
from flint import ctx,arb as A,acb as C
ctx.prec=256
def change(fn,old,new):
    s=inspect.getsource(fn)
    assert s.count(old)==1
    t=s.replace(old,new)
    print(fn.__name__,old,'=>',new,hashlib.sha256(t.encode()).hexdigest())
    d=fn.__globals__.copy()
    exec(compile(t,'numerical-mutant','exec'),d)
    return d[fn.__name__]
with contextlib.redirect_stdout(io.StringIO()):
    Z,H=waves.solve('Z',2,30)
    R,T=waves.solve('B',2,30)
def check(Z,R,T):
    w=A(3)/10
    q=(2+waves.I*w)/(2-waves.I*w)
    r=waves.sq(R)
    V=waves.sq(T)+2*r*w*w/(4+w*w)
    U=4*r*w/(4+w*w)
    return max(abs(Z-R*q).upper(),abs((1-Z*R.conjugate())-(V-waves.I*U)).upper())
assert check(Z,R,T)<A('1e-35')
print('control phase and Stokes PASS')
for a,b in [('2+waves.I*w','2-waves.I*w'),('V-waves.I*U','V+waves.I*U'),('U=4*r','U=0*r'),('2*r*w*w','r*w*w')]:
    res=change(check,a,b)(Z,R,T)
    assert res>A('0.01')
    print('REJECT',res.str(12))
def shape():
    a,b,O=waves.ang()
    return a*3/A(5).sqrt()+30*A(5).sqrt()*b,6*(-O[0]/6)+O[0]
with contextlib.redirect_stdout(io.StringIO()):s,t=shape()
assert s.contains(0) and t.contains(0)
print('control shape and odd parity PASS')
for a,b,idx in [('+30*','+31*',0),('3/A(5).sqrt()','1',0),('-O[0]/6','O[0]/6',1)]:
    fn=change(shape,a,b)
    with contextlib.redirect_stdout(io.StringIO()):v=fn()[idx]
    assert abs(v)>A('0.01')
    print('REJECT',v.str(12))
def alternate(fn):
    d=dict(finite.solve.__globals__,kernel=fn)
    exec(inspect.getsource(finite.solve),d)
    return d['solve'](10,8)
# A control at finite W, changing an interior term not fixed by either asymptotic law.
u=alternate(finite.kernel)
# Compare to the separate unintegrated C++ replay, not an earlier weak-form run.
line=(Path(__file__).resolve().parents[1]/'logs/volume-arm64.log').read_text().split('CASE 10 GR')[1].split('RAW 100000000 ')[1].split()
ref=C(*line[:2])
assert abs(u-ref)<A('1e-24')
bad=finite.solve(10,8,regularize=False)
assert abs(bad-ref)>A('1e-19')
print('REJECT dropping horizon primitive',abs(bad-ref).str(14),'with subtraction',abs(u-ref).str(14))
print('control finite W PASS',u.str(25))
for a,b in [('q*(t*jt+jx)','q*(t*jt-jx)'),('C0=l*K-g*z/r','C0=l*K+g*z/r')]:
    res=abs(alternate(change(finite.kernel,a,b))-u)
    assert res>A('1e-14')
    print('REJECT source mutation',res.str(12))
print('10/10 numerical mutants distinguished')
