"""Rerun the same IVPs, proving max selections are safe for interval endpoints."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import flux,interval_flux,sys
from spectrum import R,setup
calls=0
def checked_max(*args):
    global calls
    row=list(args[0]) if len(args)==1 else list(args)
    winner=max(row)
    if isinstance(winner,R):
        calls+=1
        assert all(winner.upper()>=x.upper() for x in row),row
    return winner
setup(sys.argv[1])
flux.max=checked_max
original=interval_flux.implement
def checked():
    f=original()
    f.__globals__["max"]=checked_max
    return f
interval_flux.implement=checked
for short,mod in [("flux",flux),("interval",interval_flux)]:
    path=Path(f"checked_{short}{sys.argv[1]}.dat")
    mod.run(path)
    ref=Path("evidence" if short=="flux" else short)/(short+sys.argv[1]+'.dat')
    assert path.read_bytes()==ref.read_bytes()
    print("MATCH",ref,calls,"max selections validated cumulatively")
