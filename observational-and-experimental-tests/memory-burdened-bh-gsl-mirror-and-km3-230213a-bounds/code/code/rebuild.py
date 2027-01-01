"""Recompute the two Arb blocks offline and compare to the printed balls."""
if not __debug__: raise SystemExit("run without -O")
from pathlib import Path
import tempfile, subprocess, os, shlex
import check
with tempfile.TemporaryDirectory() as work:
    exe = str(Path(work)/"bounds")
    flags = shlex.split(os.environ.get("CPPFLAGS",""))+shlex.split(os.environ.get("LDFLAGS",""))
    subprocess.run([os.environ.get("CXX","c++"), "-std=c++17","-O2","-pthread",*flags,
                    "code/cert.cpp","-lflint","-lmpfr","-lgmp","-o",exe],check=True)
    lines = subprocess.check_output([exe],text=True).splitlines()
    assert len(lines)==1223 and lines[0]=="BEGIN 256" and lines[611]=="BEGIN 512" and lines[-1]=="PASS"
    for j,row in enumerate(zip(*check.blocks,strict=True)):
        lo,hi=[],[]
        for name,(a,b) in row:
            lo.append(a)
            hi.append(b)
        for start in [1,612]:
            k,v=lines[start+j].split(" ",1)
            assert k==row[0][0]
            a,b=check.interval(v)
            lo.append(a)
            hi.append(b)
        assert max(lo)<=min(hi),j
print("PASS 610 simultaneous intersections with both new blocks")
