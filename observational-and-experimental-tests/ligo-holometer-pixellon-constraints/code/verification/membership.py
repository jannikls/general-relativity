"""Verify every member and reject links, extra files and changed content."""
from pathlib import Path
import hashlib,re
root=Path(__file__).resolve().parents[1]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
manifest=root/'SHA256SUMS'
table={}
for line in manifest.read_text().splitlines():
    digest,name=line.split('  ',1)
    if not re.fullmatch('[a-f0-9]{64}',digest) or name in table:raise ValueError(line)
    table[name]=digest
actual={}
for p in root.rglob('*'):
    if p.is_symlink():raise ValueError('link '+p.name)
    if p.is_dir() or p==manifest:continue
    if not p.is_file():raise ValueError(p.name)
    actual[p.relative_to(root).as_posix()]=sha(p)
if actual!=table:raise ValueError('membership or digest mismatch')
print(f'{len(table)}/{len(table)} files verified, exact membership')
