"""Read a tar stream of the report on a remote host. Write checksums or verify them."""
import ast,hashlib,re,sys,tarfile,xml.etree.ElementTree as ET

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

files={}
with tarfile.open(fileobj=sys.stdin.buffer,mode='r|*') as tar:
    for m in tar:
        if m.isdir():continue
        require(m.isfile())
        name=m.name.removeprefix('./')
        require(name not in files)
        files[name]=tar.extractfile(m).read()
actual=files.pop('SHA256SUMS',None)
require(all(files.values()))
require(all('.lake' not in k for k in files))
for k,v in files.items():
    if k.endswith('.md'):
        for link in re.findall(r'\]\(([^)]+)\)',v.decode()):
            require(link.startswith('https://') or link=='SHA256SUMS' or link in files,(k,link))
    if k.endswith('.py'):ast.parse(v.decode())
    if k.endswith('.lean'):require(not re.search(rb'\b(sorry|admit|axiom)\b',v))
ET.fromstring(files['phase/phase.svg'])
digest=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in sorted(files.items()))
if '--verify' in sys.argv:
    require(actual==digest.encode())
    print(len(files),'files verified. Manifest SHA256',hashlib.sha256(actual).hexdigest())
else:
    sys.stdout.write(digest)
