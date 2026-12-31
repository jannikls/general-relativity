"""Optional download of the three source objects needed for table extraction."""
import csv, subprocess, hashlib
from pathlib import Path
for r in csv.DictReader(open('data/inputs.tsv'),delimiter='\t'):
    if r['name'] not in ['lee.pdf','sk.tar','ew.tar']: continue
    f=Path('data/raw',r['name'])
    data=f.read_bytes() if f.exists() else subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','120',r['url']])
    if hashlib.sha256(data).hexdigest()!=r['sha256']:
        raise SystemExit('Version mismatch for '+r['name'])
    if not f.exists(): f.write_bytes(data)
    print(f,'OK')
