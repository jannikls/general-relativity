"""Reject eight faults in three interpreter modes using disposable copies."""
from pathlib import Path
import tempfile,shutil,subprocess,sys,ast,os
src=Path(__file__).resolve().parents[1]
def exercise():
    with tempfile.TemporaryDirectory() as name:
        tmp=Path(name)/'copy'
        shutil.copytree(src,tmp,ignore=shutil.ignore_patterns('__pycache__'))
        env=dict(os.environ)
        env.pop('PYTHONPATH',None)
        for f in sorted((tmp/'src').glob('*.py')):
            count=sum(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(f.read_text())))
            if count:
                for mode in ('-O','-OO'):
                    r=subprocess.run([sys.executable,mode,f.name],cwd=tmp/'src',env=env,capture_output=True,timeout=240)
                    if not r.returncode or b'RuntimeError: Python optimization disables certificate checks' not in r.stderr:
                        raise ValueError(f.name,mode)
                    print('guard',f.name,mode)
        def test(label,script,target,change,args=(),short=False):
            f=tmp/target
            old=f.read_bytes(); new=change(old.decode()).encode()
            if old==new:raise ValueError(label)
            f.write_bytes(new)
            try:
                for mode in ['', '-O','-OO']:
                    r=subprocess.run([sys.executable,*([mode] if mode else []),script+'.py',*args],cwd=tmp/'src',env=env,capture_output=True,timeout=240)
                    msg=(r.stderr if r.returncode else r.stdout).decode().splitlines()
                    print(label,mode or 'normal','exit',r.returncode,('REJECT' if r.returncode else 'ACCEPT'),msg[-1][:150] if msg else '',flush=True)
                    if (r.returncode==0 or (mode and 'optimization' not in msg[-1]) or not mode and not any(s in msg[-1] for s in ('AssertionError','ValueError','RuntimeError'))):raise ValueError('unexpected staged result',msg[-3:])
            finally:f.write_bytes(old)
        def replace(a,b):return lambda s:s.replace(a,b,1)
        test('forged-axiom','verify','evidence/accepted.log',replace('propext','sorryAx'))
        test('changed-static-log','verify','evidence/static.log',replace('-20','-21'))
        test('wrong-static-target','static','src/static.py',replace('expected=[[-20','expected=[[-21'))
        test('bad-disk-index','spectrum','src/spectrum.py',replace('N=14400','N=14399'),('256',))
        test('changed-spin-row','screens','src/kerr.json',replace('0.2263508868009777','0.3263508868009777'))
        test('bad-cone','screens','src/kerr.json',lambda s:s.replace('0.2263508868009777','0.000001').replace('-0.2614567379522733','0.00000001'))
        test('perturbed-operator','spectrum','src/operators.json',replace('"33/4"','"8250000000001/1000000000000"'),('256',))
        test('fake-gram-bound','joint','src/joint.py',replace("R('0.071')","R('0.8')"))
exercise()
