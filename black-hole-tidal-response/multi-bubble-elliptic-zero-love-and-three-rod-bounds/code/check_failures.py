"""Regression tests. All changes are confined to disposable copies."""
import os, shutil, subprocess as sp, sys, tempfile
from pathlib import Path
if not __debug__: raise SystemExit("Use ordinary Python.")
def reject(cmd, env=None, marker="AssertionError"):
    p=sp.run([sys.executable,*cmd],text=True,capture_output=True,env=env,cwd=dest)
    if p.returncode==0 or marker not in p.stderr:
        raise RuntimeError((cmd,p.stdout,p.stderr))
with tempfile.TemporaryDirectory() as work:
    dest=Path(work)/'check'
    dest.mkdir()
    for pat in ['*.py','*.dat','*.tsv','*.lean']:
        for f in Path('.').glob(pat): shutil.copy(f,dest)
    shutil.copytree("logs",dest/"logs")
    for prog in ['breaker.py','jets.py','exact.py','validate.py']:
        for opt in ['-O','-OO']:
            reject([opt,prog,"256","1"],marker='Verification requires assertions')
        reject([prog],dict(os.environ,PYTHONOPTIMIZE="1"),'Verification requires assertions')
        print(prog,'rejected all three optimization settings')
    for path,old,new in [
        ("arb-arm","jets 240","jets 2400"),
        ("arb-linuxA","tests 72","tests 720"),
        ("breaker-linuxB","nodes 162692","nodes 1626920"),
        ("breaker-linuxA","order 115","order 87"),
        ("breaker-arm","patch 0 0 1","patch 0 0 0"),
        ("breaker-arm","PASS","PASS\nPASS"),
        ("breaker-arm","PASS","FAIL\nPASS"),
        ("breaker-arm","0.001476811552","0.001476811542"),
        ("exact","PASS","FAIL")]:
        f=dest/'logs'/(path+'.log')
        data=f.read_text()
        assert old in data
        f.write_text(data.replace(old,new,1))
        reject(["validate.py"])
        f.write_text(data)
        print(path,repr(new),"rejected")
    for mode in [0,1]:
        f=dest/("trial%d_5.dat"%mode)
        lines=f.read_text().splitlines(True)
        for altered in [lines[:-1], lines+[lines[0]]]:
            f.write_text("".join(altered))
            reject(["breaker.py","256","cover"])
        f.write_text("".join(lines))
        print("trial",mode,"missing and duplicate rejected")
print("PASS")
