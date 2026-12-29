#!/usr/bin/env python3
"""Offline verification from the code archive. Lean source replay is a separate build."""
import hashlib
from pathlib import Path
import subprocess
import sys
if sys.flags.optimize:
    raise SystemExit("Unoptimized Python required")
root=Path(__file__).resolve().parent
def run():
    manifest=root/'SHA256SUMS'
    if manifest.is_file():
        for row in manifest.read_text().splitlines():
            h,f=row.split('  ',1)
            assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
        print("PASS archive digests",flush=True)
    for name,args in [('lean/check_evidence.py',[]),('checks/verify_all.py',['--lean-tables',*sys.argv[1:]])]:
        subprocess.run([sys.executable,'-B',name,*args],check=True,cwd=root)
if __name__=='__main__':run()
