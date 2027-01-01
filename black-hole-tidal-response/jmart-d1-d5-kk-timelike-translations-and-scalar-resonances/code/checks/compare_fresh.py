"""Check the complete freshly generated jobs, omitting only run metadata and timers."""
if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import json
from pathlib import Path
def read(name): return Path(name).read_text().splitlines()
for precision in (256,512):
    a,b='fresh-'+str(precision),'../logs/setC-'+str(precision)
    def spectral(file):
        header,*rows=map(json.loads,read(file+'.jsonl'))
        assert header['bits']==precision and header['threads']==1 and len(rows)==20
        for row in rows:
            assert row.pop('seconds')>=0
        return rows
    assert spectral(a)==spectral(b)
    for ext,n in [('.check',17),('.infinite',17),('-PN.jsonl',10),('.continuous',10),('.fisher',10)]:
        live,saved=read(a+ext),read(b+ext)
        assert len(live)==n and live[1:]==saved[1:],(a,ext)
    print(precision,'all spectral rows, both enclosure systems, grid, overlaps and Fisher projections match')
assert read('fine-PN.jsonl')[1:]==read('../logs/fine-PN.jsonl')[1:]
print('PASS including fine grid')
