"""Compare *printed* closed decimal intervals by exact rationals."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
from fractions import Fraction as F
import re,sys,pathlib
base=pathlib.Path(sys.argv[1])
hosts=['runC','runB','runA']
columns=['lambda','Gamma','x','n','Sgen','slack']
def ball(t):
    m,r=map(F,t.strip('[]').split(' +/- '))
    assert r>=0
    return (m-r,m+r)
def meet(b):
    low=max(l for l,h in b)
    high=min(h for l,h in b)
    assert low<=high
    return low,high
def layout(lines):
    # Check each block before pooling precisions or comparing by position.
    it=iter(lines[2:])
    for bits in (256,512):
        assert next(it)==f'bits={bits}'
        for radius in (56,71):
            for p,num in ((1,35),(2,75),(1,48),(2,93)):
                assert next(it).startswith(f'p {p} 100w {num} steps ')
            assert next(it)==f'PASS {bits} {radius}'
        for p in (1,2):
            for count in (12,24):
                for band in ('amp','abs'):
                    for _ in range(count):
                        assert next(it).startswith(f'p {p} 100w [')
                    assert next(it).startswith(f'SUM {p} {count} {band} area,rad,gen,lower ')
        assert next(it)==f'PASS Gauss {bits} 56'
    assert next(it,None) is None
byhost=[]
for host in hosts:
    lines=(base/('scattering-'+host+'.txt')).read_text().splitlines()
    layout(lines)
    rows=[]
    for l in lines:
        if l.startswith('p '):
            row=[ball(l.split(' '+key+' ')[1].split(']')[0]) for key in columns]
            g,x=row[1],row[2]
            assert g[1]<1 and ((g[0]>0 and x[0]>0) or (g[1]<0 and x[1]<0))
            assert row[3][0]>0 and row[5][0]>0
            rows.append(row)
        if l.startswith('SUM '):
            row=list(map(ball,re.findall(r'\[[^\]]+\]',l)))
            assert len(row)==4 and row[2][0]>row[3][1]>0
            rows.append(row)
    assert len(rows)==320
    byhost.extend([rows[:160],rows[160:]])
total=0
for k in range(160):
    for j in range(len(byhost[0][k])):
        meet([r[k][j] for r in byhost])
        total+=1
for k in range(4):
    for j in range(6):
        meet([r[k+d][j] for r in byhost for d in (0,4)])
print('common 3-host x 2-precision interval intersections',total,'plus 24 across both match radii')
for group in ('observer','dimensions','fields'):
    data=[(base/(group+'-'+host+'.txt')).read_text().splitlines()[2:] for host in hosts]
    size={'fields':39,'dimensions':39,'observer':20}[group]
    for q in data:
        assert len(q)==2*size
        for offset,bits in ((0,256),(size,512)):
            part=q[offset:offset+size]
            assert part[0]==f'bits={bits}'
            assert not any(l.startswith('FAIL') for l in part)
            if group=='fields':
                assert part[-11]=='CHECKS passed 2655 failed 0'
                assert part[-6]==f'PASS {bits} 56' and part[-1]==f'PASS {bits} 71'
            else:
                assert part[-1]==f'PASS {bits}'
                if group=='dimensions':
                    assert part[1]=='4D exact physical interior 2355 charged rotating equality 787'
    for lines in zip(*data):
        if len(set(lines))==1:continue
        assert all(q.startswith('p ') for q in lines)
        for key in columns:meet([ball(l.split(' '+key+' ')[1].split(']')[0]) for l in lines])
    print(group,len(data[0]),'output lines checked per host, excluding host and interpreter headers')
text=(base/'build.log').read_text()
expected=[]
for name in ('Geometry','Radiation','Consequences','Sharp','Horizons'):
    for line in pathlib.Path(__file__).with_name(name+'.lean').read_text().splitlines():
        if line.startswith('namespace '): ns=line.split()[1]
        if line.startswith('theorem '): expected.append(ns+'.'+line.split()[1])
actual=re.findall(r"^'([A-Za-z0-9_.']+)' (?:depends on axioms: \[[^\n]*\]|does not depend on any axioms)$",text,re.M)
assert len(set(expected))==len(expected)==115 and actual==expected
assert 'Lean (version 4.37.1,' in text
assert 'sorryAx' not in text and 'PASS all modules' in text
for line in text.splitlines():
    if 'depends on axioms' in line:
        assert set(line.split('[')[-1].strip(']').split(', ')) <= {'propext','Classical.choice','Quot.sound'}
mutants=(base/'mutants.log').read_text().splitlines()
assert mutants[0]=='control statements compiled: 35' and mutants[-1]=='35 rejected of 35'
assert [l.split()[:2] for l in mutants[1:-1]]==[['REJECT',str(k)] for k in range(1,36)]
extra=(base/'extra.log').read_text().splitlines()
assert 'Lean (version 4.37.1,' in extra[0]
assert extra[2]=='Independent controls accepted' and extra[-1]=='12 of 12 rejected'
cases=[line.split(' REJECT ')[0].split()[:2] for line in extra[3:-1] if ' REJECT ' in line]
assert len(cases)==len({tuple(case) for case in cases})==12
for group,th in cases:
    assert re.search(r'^theorem '+re.escape(th)+r' ',pathlib.Path(__file__).with_name(group+'.lean').read_text(),re.M)
print('PASS 115 kernel declarations, axiom whitelist, 35 + 12 mutation reports')
