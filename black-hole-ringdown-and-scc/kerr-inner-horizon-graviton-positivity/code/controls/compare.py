"""Verify every keyed worker payload, including excluded rows."""
from pathlib import Path
import hashlib,sys
def collect(root):
    jobs="axis peaks summit field west east north south fine fine512 low rest wings".split()
    out={}
    for job in jobs:
        for line in (Path(root)/(job+'.log')).read_bytes().splitlines():
            if not line.startswith(b'ROW '):continue
            key,raw=line.split(b' : ',1)
            key=job+' '+key.decode()
            assert key not in out
            out[key]=hashlib.sha256(raw).hexdigest()
    return out
assert __debug__
if len(sys.argv)==3 and sys.argv[1]=='--index':
    data=collect(sys.argv[2])
    for key in sorted(data):print(data[key],key)
else:
    data=collect('logs')
    expected={k:v for v,k in (s.split(' ',1) for s in Path('records/payloads.txt').read_text().splitlines())}
    assert data==expected
    for p in (256,512):
        n=sum(k.split()[2]==str(p) for k in data)
        assert n==3607
        print("PASS",p,n,"exact keyed payloads")
    assert len(data)==7214
    print("PASS 7214/7214 records")
