if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
src=Path('generate.py').read_text().split("build('base'")[0]
exec(src.replace('if e==1:', 'if False:'))
build('frontier',2,5,1)
