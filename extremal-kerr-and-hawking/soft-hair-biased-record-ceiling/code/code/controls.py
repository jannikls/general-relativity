"""Extra tests. None of these mutations are proof inputs."""
from flint import arb as R,ctx
import runpy,sys,contextlib,io,pathlib
ctx.prec=256;ctx.threads=1
assert __debug__
pi=R.pi();eta=R('1.00001')
for h,c in [(R('113.5'),R('16.25')),(R(92),R('2.5'))]:
    N=R(10)**24
    k=h*N
    D=eta*4*pi/(c*N)/12
    b=k/(1+k*D)
    assert (-(k-b)/k+b*D).contains(0)
    full=(k/b).log()+R('1e-10')
    half=(1+eta*pi*h/(6*c)).log()+R('1e-10')
    jet=(2*h/(eta*c)).log()-1
    print('h,c',h.str(6),c.str(6),'full',full.str(17),'half',half.str(17),'MI lower',jet.str(17))
    assert half<jet<full
# Probe actual assembled code. A smaller output alone cannot detect an undercharge.
code=pathlib.Path('certify.py').read_text()
sys.argv=['certify.py','256']
def test(edit,replace,guard):
    assert code.count(edit)==1
    p=pathlib.Path('attempt.py');p.write_text(code.replace(edit,replace))
    out=io.StringIO()
    with contextlib.redirect_stdout(out):
        obj=runpy.run_path(str(p))
    print('TARGET TERMINAL TEST ACCEPTED',edit,'=>',replace,obj['total'].str(19))
    guard(obj)
    print('FORMULA CHECK REJECTED faulty cost')
def check_plane(obj):
    b=obj['b']; w=obj['width'][0]
    # The sparse branch has no pair-spread slope. Its plane is
    # the smallest slope among the shared b/64 nodes in row 0.
    key=obj['upint'](b/64)
    plane=min((u for u in obj['planes'] if u[2]==key and obj['witness'][u]==0),key=lambda u:u[1])
    charged=R(plane[1])/obj['unit']
    exact=1/(2*b*w*w)
    print('sparse position coefficient charged',charged.str(16),'required',exact.str(16))
    assert charged<exact
def check_missing(obj):
    p=obj['pf'][2]
    base=obj['rho']
    mean=p*sum(R(3)*i/4**i for i in range(1,20))
    assert mean>p
    print('partial fine mean',mean.str(12),'charged',p.str(12),'gap nats/mass >',((mean-p)*base.log()/obj['b']).lower().str(12))
test('1/(2*b*w**2)','1/(4*b*w**2)',check_plane)
test('4*pf[j]*log(rr[j])/3','pf[j]*log(rr[j])',check_missing)
