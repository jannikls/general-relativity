"""Optional download of the five source PDFs and four strain files. No overwrites."""
import csv, hashlib, sys, tempfile, shutil
from pathlib import Path
from urllib.request import urlopen
records={r['file']:r for r in csv.DictReader(Path('search/sources.tsv').open(),delimiter='\t')}
figs=['papers/'+k+'.pdf' for k in ['1703.08503','1410.6211','1910.00593','2209.07543','2404.14569']]
strain=['data/strain/'+k+'.hdf5' for k in ['H_O4a','L_O4a','H_O4b','L_O4b']]
def digest(p,alg):
    with p.open('rb') as f:return hashlib.file_digest(f,alg).hexdigest()
def valid(p,r):
    return p.stat().st_size==int(r['bytes']) and digest(p,'sha256')==r['sha256']
def verify(tag):
    name='data/strain/'+tag+'.hdf5'
    p=Path(name)
    r=records[name]
    suffix=r['source'].split('/')[-1]
    expected,=[s.split()[0] for s in Path('search/'+tag[2:]+'.md5').read_text().splitlines() if suffix in s]
    return valid(p,r) and digest(p,'md5')==expected
def get(name):
    p=Path(name)
    r=records[name]
    if not p.exists():
        p.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=p.parent) as tmp:
            q=Path(tmp)/'download'
            with urlopen(r['source'],timeout=120) as a,q.open('wb') as b:
                shutil.copyfileobj(a,b)
            if not valid(q,r): raise ValueError('input differs from archived release '+name)
            p.hardlink_to(q)
    if not valid(p,r):raise ValueError(name)
    if name in strain and not verify(p.stem):raise ValueError('release digest '+name)
    print('verified',name)
if __name__=='__main__':
    for k in figs+strain:get(k)
