"""Form a conservative input to debits.py over all original numerical runs."""
from fractions import Fraction as Q
from pathlib import Path
import sys
if not __debug__: raise SystemExit('use ordinary Python')
out=Path(sys.argv[1])
out.mkdir()
dirs=[Path('logs')/h/p for h in ('arm','linuxA','linuxB') for p in ('256','512')]
for name in ['charges','negative','l1','l-1','l2','l-2','excA0','excB0','gain','matter','extra','weyl']:
    tables=[(d/(name+'.txt')).read_text().splitlines() for d in dirs]
    assert len(set(map(len,tables)))==1
    count=0
    with (out/(name+'.txt')).open('w') as f:
        for i,rs in enumerate(zip(*tables)):
            if name in ('matter','extra','weyl') and not i:
                print(rs[0],file=f)
                continue
            if len(set(rs))==1:
                print(rs[0],file=f)
                continue
            count+=1
            r=[line.split() for line in rs]
            assert len(set(map(len,r)))==1
            fields=list(zip(*r))
            if name in ('matter','extra','weyl'):
                assert all(len(set(z))==1 for z in fields[:6]+fields[7:])
                assert all(int(x)!=99000000 for x in fields[6])
                r[0][6]=min(fields[6],key=int)
            elif name.startswith(('l','exc')):
                start=1 if name.startswith('l') else 2
                assert all(len(set(z))==1 for z in fields[:start])
                for j,z in enumerate(fields[start:]):
                    r[0][j+start]=(max if j%2 else min)(z,key=Q)
            elif name=='gain':
                # debits.py reads the first entry only to decide exclusions.
                assert all(x!='fail' for x in fields[0])
                r[0][0]=min(fields[0],key=Q)
            else:raise ValueError((name,i))
            print(*r[0],file=f)
    print(name,len(tables[0]),'variant rows',count)
print('ENVELOPE_INPUTS_OK')
