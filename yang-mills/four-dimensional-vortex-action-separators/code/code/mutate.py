"""One change at a time in the disposable remote copy. Require the intended assertion."""
import json,sys,subprocess
from pathlib import Path
assert __debug__
def run(name,cmd,needle,src=None,edit=None):
    if src:
        p=Path(src)
        prev=p.read_text()
        new=edit(prev)
        assert prev!=new
        p.write_text(new)
    try:
        r=subprocess.run([sys.executable,'-B']+cmd.split(),text=True,capture_output=True)
        s=r.stderr
        assert r.returncode==1 and 'AssertionError' in s and needle in s,(name,s,r.stdout[-500:])
        print('REJECTED',name,'|',next(t.strip() for t in s.splitlines() if needle in t))
    finally:
        if src:p.write_text(prev)
def code(label,cmd,old,new,needle):
    run(label,cmd,needle,cmd.split()[0],lambda s:s.replace(old,new))
cert='code/certify.py 256 '
def core(s):
    f=json.loads(s)
    a=f['a'][0]
    j=next(i for i,t in enumerate(a) if t)
    a[j]+=100000; a[-j-1]+=100000
    return json.dumps(f)
run('parity-preserving core corruption',cert+'2 su','e<arb','data/sucore2.json',core)
def link(s):
    f=json.loads(s)
    a=f['p'][1][3]
    j=next(i for i,t in enumerate(a) if t)
    a[j]=0.1; a[-1-j]=-0.1
    return json.dumps(f)
run('odd interior connection perturbation',cert+'3 short','assert upper','data/short3.json',link)
for n,old,new in [(2,'9.87617','9.87616'),(3,'4.38754','4.38752')]:
    code('overclaim '+new,cert+str(n)+' su',old,new,'assert upper')
code('reverse commutator',cert+'3 su','[0,1,1,0,-1,-1]','[0,-1,-1,0,1,1]','assert d<')
code('missing corner correction','code/toron.py 256','F=F*w','F=F','assert abs(A[i,j])')
code('wrong 34 SU3 commutator','code/toron.py 256',' t=arb(1) if xy',' if n==3:Q=I\n  t=arb(1) if xy','assert abs(A[i,j])')
for old,new in [('625000','600000'),('14500000','14000000')]:
    code('underprice '+new,'code/floor.py 512',old,new,'assert surplus')
code('underprice cross coupling','code/floor.py 512',"'36.4'","'36.2'",'assert k1')
code('invalid Haar lower bound','code/entropy_check.py','3/(4*t)','3/(8*t)','assert z>')
code('insufficient moment cap','code/floor.py 512',"<arb('1.021')","<arb('1.019')",'assert (arb')
print('PASS 12 targeted failures')
