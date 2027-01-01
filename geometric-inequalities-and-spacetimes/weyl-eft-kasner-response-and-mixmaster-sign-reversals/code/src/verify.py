"""Read-only validation of the delivered tree. Run on the primary Linux worker."""
from guard import archive, files
archive()
from pathlib import Path
import json,re,xml.etree.ElementTree as ET
from collections import Counter
import csv,math
root=Path('.')
E=root/'evidence'
docs=list(root.glob('*.md'))
if not (not (root/'.staged.md').exists()): raise AssertionError('verify.py check 9')
for doc in docs:
    for target in re.findall(r'\]\(([^ )]+)\)',doc.read_text()):
        if not target.startswith('https://'):
            if not (Path(target).is_file()): raise AssertionError((doc,target))
    if not (doc.read_text().count('$$')%2==0): raise AssertionError('verify.py check 14')
if not (all(Path(f+'.md').stat().st_size>500 for f in ('README',))): raise AssertionError('verify.py check 15')
ET.parse(E/'turn.svg')
for filename in ('walls','forces'):
    table=json.loads((E/(filename+'.json')).read_text())
    for op,k in [('J',4),('X2',6),('Y2',6)]:
        data=table[op]
        if filename=='walls':
            if not (sum(map(len,data.values()))==dict(J=429,X2=1359,Y2=945)[op]): raise AssertionError('verify.py check 22')
            data={'action':data}
        else:
            if not (set(data)=={'s1','s2','s3','energy'}): raise AssertionError('verify.py check 24')
        for key,F in data.items():
            for a,L in F.items():
                d=sum(map(int,a.split(',')))
                if not (d%2==0): raise AssertionError('verify.py check 28')
                for row in L:
                    if not (d+sum(row[:3])+2*sum(row[3:-1])==k+2): raise AssertionError('verify.py check 30')
for kind in ('symbolic','tensor','forces','signs','crosshost','lean'):
    if not ('PASS' in (E/(kind+'.log')).read_text()): raise AssertionError('verify.py check 32')
for h in ('arm64-run','linux-b','linux-a'):
    for job in ('balls','turn-balls'):
        if not ((E/(h+'-'+job+'.log')).read_text().count('PASS')==3): raise AssertionError('verify.py check 35')
for h in ('arm64-run','linux-a'):
    for kind in ('ode','turn','events'):
        if not ((E/h/(kind+'.log')).read_text().rstrip().endswith('PASS')): raise AssertionError('verify.py check 38')
    paths=list((E/h).glob('*.csv'))
    if not (len(paths)==13): raise AssertionError('verify.py check 40')
    for file in paths:
        with file.open() as inp:
            rows=csv.reader(inp)
            width=len(next(rows))
            for count,row in enumerate(rows,1):
                if not (len(row)==width and all(math.isfinite(float(x)) for x in row)): raise AssertionError('verify.py check 46')
            if not (count=={'events.csv':161,'turn.csv':377}.get(file.name,201)): raise AssertionError('verify.py check 47')
lean=(E/'lean.log').read_text()
if not ('BASELINE 77 theorems PASS' in lean and '20 distinct altered claims rejected' in lean): raise AssertionError('verify.py check 49')
if not (len(re.findall('^theorem ',Path('lean/Kasner.lean').read_text(),re.M))==77): raise AssertionError('verify.py check 50')
if not ('sorryAx' not in lean): raise AssertionError('verify.py check 51')
names=re.findall(r'^theorem (\w+)',Path('lean/Kasner.lean').read_text(),re.M)
isolated=(E/'isolated.log').read_text()
for report in (lean,isolated):
    expected=["'Weyl24."+x+"' depends on axioms: [propext, Classical.choice, Quot.sound]" for x in names]
    if len(set(names))!=77 or [x for x in report.splitlines() if 'depends on axioms' in x]!=expected:
        raise ValueError('Integrity: theorem dependencies')
mutants=re.findall(r'^mutant (\w+) line (\d+)',lean,re.M)
if len(set(x for x,_ in mutants))!=20 or re.findall(r'^REJECTED (\w+)',isolated,re.M)!=[x for x,_ in mutants]:
    raise ValueError('Integrity: negative controls')
lines=Path('lean/Kasner.lean').read_text().splitlines()
for name,number in mutants:
    section=isolated.split(f'BEGIN {name} {number}\n')[1].split('REJECTED '+name)[0]
    if '-'+lines[int(number)-1]+'\n' not in section or not re.search(r'^Single\.lean:\d+:\d+: error:',section,re.M):
        raise ValueError('Integrity: missing diagnostic')
print('PASS 77 exact standard dependency lists and 20 isolated theorem rejections')
print('PASS documents, internal links, SVG, polynomial degrees, logs, 26 finite CSVs, Lean counts')
