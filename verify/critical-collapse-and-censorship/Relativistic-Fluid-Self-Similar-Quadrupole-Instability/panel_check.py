import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Remote coverage test. Records are parsed as exact integers in printed units."""
from hashlib import sha256
from pathlib import Path
import re
def require(cond):
    if not cond: raise ValueError('invalid certificate or join')
def validate(data):
    lines=data.decode('ascii').splitlines()
    require(len(lines)==49 and lines.pop(0)=='Newton disk 352156 +/- 320 e-6 count 1 margin > 0.00015')
    pat=r'panel (\d+) \[(\d+),(\d+)\]/1000000 orientation -1'+4*r' \[(-?\d+),(-?\d+)\]e-16'+r' rates 341 420 /1000 signs - \+'
    records={}
    for pos,line in enumerate(lines):
        match=re.fullmatch(pat,line)
        require(match)
        i,left,right,*v=map(int,match.groups())
        require(i==pos//3+16*(pos%3) and i not in records and left<right)
        require(all(v[j+1]-v[j]==1 for j in range(0,8,2)))
        records[i]=(left,right,v[:4],v[4:])
    require(set(records)==set(range(48)) and records[0][0]==0 and records[47][1]==10600)
    require(records[6][1]==records[7][0]==140)
    span=[]
    for i in range(47):
        a,b=records[i],records[i+1]
        require(a[1]==b[0])
        for j in (0,2):
            ends=a[3][j:j+2]+b[2][j:j+2]
            span.append(max(ends)-min(ends))
    require(len(span)==94 and max(span)<98 and max(span)+1<100)
    return ('PASS 48 closed panels, 47 joins, 140/1000000 shared, Newton count 1, '
            f'orientation -1, max width 1, max join span {max(span)} in 1e-16')
def compare(reference,release,sanitize):
    digest=sha256(reference).hexdigest()
    require(digest=='503f27333d9a9b7b8f6bba5b224446a10cbffe53d159d770f3df4774b259456e')
    lines=[]
    for name,data in [('release',release),('sanitize',sanitize)]:
        lines.append(name+' '+validate(data))
        require(data==reference)
        lines.append(name+' byte-identical '+digest)
    # Negative controls for joins, ordering, and contour, independent of byte equality
    for bad in [reference.replace(b'140,156',b'141,156'),reference.replace(b'count 1',b'count 2'),
                reference.replace(b'panel 17 ',b'panel 18 '),reference.replace(b'29959318283172887,29959318283172888',b'29959318283173187,29959318283173188',1)]:
        try:validate(bad)
        except ValueError:continue
        raise RuntimeError('mutation accepted')
    lines.append('PASS rejected gap, wrong count, duplicate index and displaced root')
    return '\n'.join(lines)
if __name__=='__main__':
    root=Path(__file__).resolve().parent
    print(compare(*(root.joinpath(n+'.txt').read_bytes() for n in ('certificate','records/release','records/sanitize'))))
