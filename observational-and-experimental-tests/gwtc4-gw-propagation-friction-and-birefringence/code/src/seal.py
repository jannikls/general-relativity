"""Write an ordered seal or verify both file inventory and contents."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from pathlib import Path
import hashlib,sys
assert Path('README.md').exists() and Path('src/Propagation.lean').exists()
assert not Path('.staged.md').exists()
paths=sorted(Path('.').rglob('*'),key=str)
assert all(not p.is_symlink() and p.name not in ('.lake','__pycache__','work') for p in paths)
def entry(p):
    with p.open('rb') as f: h=hashlib.file_digest(f,'sha256').hexdigest()
    return f'{h}  {p}\n'
files=[p for p in paths if p.is_file() and str(p) not in ('SHA256SUMS',)]
content=''.join(map(entry,files))
seal=Path('SHA256SUMS')
if sys.argv[1:]==['--write']:seal.write_text(content)
assert seal.read_text()==content
print('SHA256SUMS inventory and digests OK for',len(files),'files')
