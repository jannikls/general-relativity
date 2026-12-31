"""Remote only. Exercise the original verifier on disposable copies."""
import report,verify,csv,json
from fractions import Fraction as R
from pathlib import Path
assert __debug__
table=Path('data/cover.csv')
base=table.read_text()
prior=Path('data/previous.csv')
entries=json.loads(Path('data/ledger.json').read_text())
def reject(tag,func):
    try:func()
    except AssertionError:print('NEGATIVE',tag,'rejected')
    else:raise RuntimeError('escaped: '+tag)
def check():
    report.chain(entries)
# Exercise report.py's own CSV regeneration check at *all* seams, not rounding a float.
for sign in [1,-1]:
    rows=base.splitlines()
    for j in range(2,311):
        v=rows[j].split(',')
        v[2]=str(R(v[2])+R(sign,10**100))
        table.write_text('\n'.join(rows[:j]+[','.join(v)]+rows[j+1:])+'\n')
        try:check()
        except AssertionError as e:assert e.args==('data/cover.csv',)
        else:raise RuntimeError('CSV mutation passed')
    table.write_text(base)
    print('ORIGINAL rejected 309/309 CSV left-edge edits',sign,'* 10^-100')
# Also alter the imported source itself. This must fail before comparing the regenerated CSV.
old=prior.read_text()
for j in [1,11,19,27,297,300]:
    rows=old.splitlines()
    v=rows[j].split(',');v[2]=str(R(v[2])+R(1,10**90));rows[j]=','.join(v)
    prior.write_text('\n'.join(rows)+'\n')
    reject('upstream gap '+str(j),check)
    prior.write_text(old)
for ix,field,tag in [(300,4,'closed extremal edge'),(296,10,'increased legacy credit'),(1,6,'lower debit')]:
    rows=old.splitlines(); v=rows[ix].split(',');v[field]=str(int(v[field])+(-1 if field==6 else 1));rows[ix]=','.join(v)
    prior.write_text('\n'.join(rows)+'\n')
    reject(tag,check)
    prior.write_text(old)
D,d=verify.load(512)
for n,v in [(0,'0.5'),(1,'0.001'),(2,'600'),(3,'3'),(4,'0.001')]:
    r=next(k for k in D if k[:2]==(2,2))
    t=D[r][n];D[r][n]=v
    reject('bound/order '+str(n),lambda:verify.check_direct(D))
    D[r][n]=t
# Positive control and adversarial shifts of actual raw quantities past roundoff.
u=verify.ledger(D,d,512,True)
def validate():
    import contextlib,io
    with contextlib.redirect_stdout(io.StringIO()):
        rendered,lat=verify.combine([verify.ledger(D,d,512,True),u])
    assert rendered==entries and lat==Path('data/latitude.csv').read_text()
validate()
for tag,v,i in [('direct inflation',D[r],5),('group loss inflation',next(iter(d['fine'].values())),0),
                ('gain removal',max([v for k,v in D.items() if k[:2]==(2,2)],key=lambda a:verify.endpoint(a[6],-1)),6)]:
    orig=v[i];v[i]='0' if tag=='gain removal' else '200'
    reject(tag,validate);v[i]=orig
validate()
print('PASS stock and raw adversaries')
