"""Inject faults in memory. All source logs remain unchanged."""
import contextlib, io, re
import verify as a
assert __debug__
read=a.read
def test(name, driver, log, pattern, replacement):
    path=log+'-linux-A.log' if log!='lean' else 'lean.log'
    original=read(path)
    changed,n=re.subn(pattern,replacement,original,count=1,flags=re.M)
    assert n==1 and changed!=original,name
    a.read=lambda k:changed if k==path else read(k)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            if log=='lean':driver()
            else:driver('linux-A')
    except AssertionError:
        print('REJECT',name)
    else:
        raise AssertionError('mutation survived '+name)
    finally:
        a.read=read
with contextlib.redirect_stdout(io.StringIO()):
    a.formal()
    for f in (a.coarse,a.fine,a.slope,a.machinery):f('linux-A')
test('missing positive azimuth',a.coarse,'integral-800',r'^MODE 512 2 2 .*','')
test('missing negative azimuth tail',a.coarse,'spins',r'^MODE 256 24 -2 .*','')
test('zero soft shift',a.coarse,'soft',r'^PASS 256 800 .*','PASS 256 800 0')
test('wrong soft degree',a.coarse,'soft',r'^  l=17 ','  l=18 ')
test('missing endpoint cell',a.fine,'fine',r'^CELL 5 .*','')
test('repeated endpoint cell',a.fine,'fine',r'^CELL 6 ','CELL 7 ')
test('zero initial tail radius',a.fine,'fine',r'^PLAN 259 .*','PLAN 259 initial=0')
test('missing low frequency charge',a.fine,'fine',r'^TAIL 2 2 .*','')
test('reversed endpoint sign',a.fine,'fine',r' raw=.*? lo=',' raw=1 lo=')
test('incorrect derivative',a.slope,'slope',r'^SOFT_D 512 .*','SOFT_D 512 0')
test('missing derivative degree',a.slope,'slope',r'^DERIV 256 20 .*','')
test('different kernel',a.formal,'lean','Lean \\(version 4.37.1','Lean (version 4.36.0')
test('extra axiom',a.formal,'lean','Quot.sound','Quot.sound, arbitrary')
test('removed memory limit',a.machinery,'fine','virtual_limit_KiB=1800000','virtual_limit_KiB=unlimited')
