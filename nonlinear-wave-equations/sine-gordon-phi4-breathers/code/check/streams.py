"""Verify the job digests, including streams distributed as three concatenated tables."""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict

def streams(root):
    jobs=defaultdict(bytearray)
    for name in ('bounds.txt','leaves.tsv','columns.tsv'):
        for line in (root/'cert/geometry'/name).read_bytes().splitlines(True):
            row=line.decode().split()
            kind=row[0]
            if kind=='real': key='r'+row[1]+str(1+int(row[2]))
            elif kind[0] in 'QS': key='r'+kind[1]+'1'
            elif kind[0]=='P': key='a'+kind[1]
            elif kind=='branch': key='b'+row[1]
            elif kind in ('grid','fall'): key=('g' if kind=='grid' else 's')+row[1]
            elif kind=='leaf': key='s'+str(int(row[1])%48)
            elif kind=='column': key='g'+str((int(row[1])*865+int(row[2]))%48)
            else: raise ValueError(kind)
            jobs['producers-'+key].extend(line)
    assert len(jobs)==106
    for f in (root/'shot/records').glob('*.tsv'):
        key='tail-'+f.stem[1:] if f.stem.startswith('s') else 'third-'+f.stem
        jobs[key]=f.read_bytes()
    assert len(jobs)==175
    return {k:sha256(v).hexdigest() for k,v in jobs.items()}

if __name__=='__main__':
    old=streams(Path('..'))
    new=streams(Path('../replication'))
    lines=Path('streams.tsv').read_text().splitlines()
    assert lines[0].split()==['job','reference','replication']
    rows=[line.split() for line in lines[1:]]
    assert len(rows)==len(set(old))==175
    assert {k:h for k,h,_ in rows}==old
    assert {k:h for k,_,h in rows}==new
    print('PASS 175 jobs in each geometry calculation,',sum(old[k]==new[k] for k in old),'identical streams')
