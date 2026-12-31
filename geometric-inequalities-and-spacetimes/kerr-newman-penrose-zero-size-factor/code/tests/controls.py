"""Remote negative tests on actual input data, both precisions."""
import sys,json,subprocess,re
from pathlib import Path
if not __debug__:raise SystemExit("Assertions required")
P=Path('weights/full.json')
W=Path('weights/witness.txt')
raw=P.read_bytes(); lines=W.read_bytes()
def run(mode,label,condition,edit=None):
    src=Path('src/'+mode+'.py').read_text()
    if edit:
        assert src.count(edit[0])==1
        src=src.replace(*edit)
    assert src.count('for bits in [256,512]')==1
    for bit in (256,512):
        res=subprocess.run([sys.executable,'-B','-c',src.replace('[256,512]',f'[{bit}]')],text=True,capture_output=True)
        assert res.returncode==1 and re.search('^AssertionError',res.stderr,re.M),res.stderr
        err=int(re.findall('line (\\d+), in ',res.stderr)[-1])
        at=src.splitlines()[err-1].strip()
        assert condition in at,(at,condition)
        print('REJECT',bit,label,'at',mode,err,at)
for label,change,test in [
    ('duplicate x',lambda a:a['x'].__setitem__(1,3000),'i<j'),
    ('zero slope',lambda a:a['rows'][7][-1].__setitem__(40,0),'a>0'),
    ('huge slope',lambda a:a['rows'][0][-1].__setitem__(-1,2000000000),'rad>0'),
    ('inflate base target',lambda a:a['rows'][0].__setitem__(1,2000000),'s2*'),
    ('truncate shift grid',lambda a:a['rows'].pop(),'==25')]:
    a=json.loads(raw);change(a);P.write_text(json.dumps(a))
    try:run('profiles',label,test)
    finally:P.write_bytes(raw)
for label,data,test in [('skip first strip',b'\n'.join(lines.splitlines()[6:])+b'\n','lo==end'),
                        ('undercut threshold',lines.replace(b'120 667011',b'120 100000',1),'8*J<')]:
    assert lines!=data
    W.write_bytes(data)
    try:run('legacy',label,test)
    finally:W.write_bytes(lines)
print('extra data controls PASS')
for mode,old,new,expected in [
    ('profiles','403,1000','400,1000','4*D[0]/3'),
    ('profiles','64015,100000','641,1000','assert base*'),
    ('domain','9504,10000','951,1000','depth<45'),
    ('domain','3695,10000','375,1000','depth<45'),
    ('poynting','9656,10000','9657,10000','assert floor>'),
    ('poynting','2*e2*r0*h','3*e2*r0*h','raw-4*m'),
]:
    run(mode,old+' -> '+new,expected,(old,new))
print('original substitutions at both precisions PASS')
