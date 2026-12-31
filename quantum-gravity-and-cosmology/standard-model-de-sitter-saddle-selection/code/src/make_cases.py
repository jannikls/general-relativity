"""Generate single-edit Lean inputs in a disposable build directory."""
from pathlib import Path
from mutants import tests
import sys
if not __debug__: raise RuntimeError("Run without -O")
source=Path(__file__).with_name('Cert.lean').read_text()
dst=Path(sys.argv[1])
dst.mkdir(exist_ok=True)
assert len(tests)==len(set(tests))==27
for i,(before,after) in enumerate(tests):
    assert source.count(before)==1 and before!=after
    (dst/f'Case{i:02}.lean').write_text(source.replace(before,after))
