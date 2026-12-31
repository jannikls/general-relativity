"""Make a diagnostic and a partition-recording copy of the original partition method in a clean scratch dir."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
src=Path("transcript.py").read_text()
assert 'k2=m[3:]' in src
for label,prog in [('printed',src),('separate',src.replace('k2=m[3:]','k2=m[3:]+(0,)'))]:
    prog=prog.replace('if r=="ok": k+=1; continue','''if r=="ok":
            with open("leaves_'''+label+'''.txt","a") as out: print(*b,file=out)
            k+=1; continue''')
    Path(label+".py").write_text(prog)

