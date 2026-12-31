"""Test both release seal requirements in disposable copies. Run at archive root."""
from pathlib import Path
import shutil, subprocess, sys, tempfile
if not __debug__: raise SystemExit("Use assertions")
for part in ['A','B']:
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)/part
        shutil.copytree(part,root)
        def run(*opts):
            return subprocess.run([sys.executable,'-B',*opts,'verify.py'],cwd=root,text=True,
                                  stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        def reject(mode,key,*opts):
            p=run(*opts)
            assert p.returncode and key in p.stdout,p.stdout
            print(part,mode,'REJECT')
        assert run().returncode==0
        reject('optimized','Run with assertions enabled','-O')
        f=root/'SHA256SUMS'
        original=f.read_bytes()
        f.unlink()
        reject('missing','FileNotFoundError')
        f.write_bytes(original+original.splitlines(keepends=True)[0])
        reject('duplicate','AssertionError')

