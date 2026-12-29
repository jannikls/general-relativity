"""Negative controls. No compilation or network access."""
import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
import subprocess,os,tempfile,shutil
from pathlib import Path
from verify_all import ROOT,require
def tests():
    n=0
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)/'copy'
        shutil.copytree(ROOT,d)
        env=dict(os.environ,MODAL_PROFILE='disabled',PYTHONDONTWRITEBYTECODE='1')
        for p in sorted(d.glob('*.py')):
            for flag in ('-O','-OO'):
                r=subprocess.run([sys.executable,'-B',flag,p.name],cwd=d,env=env,capture_output=True)
                require(r.returncode==1 and r.stderr.strip()==b'REFUSED: optimized Python (-O/-OO)',(p.name,flag))
                n+=1
        print('PASS',n,'optimized interpreter refusals')
        def rejects(reason):
            r=subprocess.run([sys.executable,'-B','verify_all.py'],cwd=d,env=env,capture_output=True)
            require(r.returncode and b'ValueError: code inventory' in r.stderr,reason)
        p=d/'certificates.txt'
        b=p.read_bytes()
        p.write_bytes(b.replace(b'3143670651616420698',b'3143670651616420699'))
        rejects('changed')
        p.unlink()
        rejects('missing')
        p.write_bytes(b)
        (d/'unexpected').touch()
        rejects('extra')
        print('PASS extra, missing and altered code file refusals')
if __name__=='__main__':tests()
