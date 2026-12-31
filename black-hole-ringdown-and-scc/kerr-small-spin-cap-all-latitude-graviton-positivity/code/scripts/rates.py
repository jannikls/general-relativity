"""Check the returned text arrays in an evidence directory."""
from pathlib import Path
from hashlib import sha256
import csv
if not __debug__: raise SystemExit('Verification requires assertions.')
rows=list(csv.DictReader(open('data/products.csv')))
assert len(rows)==len(set(r['build'] for r in rows))==6
for row in rows:
    run=row['build']
    d=Path('logs',run[:-3])
    bits=run[-3:]
    data=(d/'out'/('ratesK'+bits)).read_bytes()
    assert sha256(data).hexdigest()==row['ratesK']=='cfe207f86fba2c018955045546a087f5eb1ec763433a5f8a46104fa806538aad'
    rates=list(map(int,data.splitlines()))
    low=[i for i,v in enumerate(rates) if v<3030]
    assert (len(rates),len(low),min(rates),max(rates))==(11616,2989,-6275,23627)
    assert all(i%88<44 for i in low)
    paths=sorted((d/'jump').glob(bits+'.farmp.*'))
    lines=[x for f in paths for x in f.read_bytes().splitlines(True) if x.startswith(b'R ')]
    assert len(paths)==9 and len(lines)==540
    assert sha256(b''.join(lines)).hexdigest()=='b2de6e86c5c2d7619af6a311eaecd881183f9c0e2de97c8f5921027a2e31b7bd'
    print(run,'full and restricted arrays verified')
