if not __debug__:
    raise SystemExit("Disable Python optimization for these checks.")
"""Ephemeral working copy only. Exercise false positives with and without a fresh seal."""
import subprocess as sp
import sys,hashlib,os,re
from pathlib import Path
if os.getenv("ALLOW_TEST_COPY") != "yes":raise RuntimeError("Run in a disposable copy with ALLOW_TEST_COPY=yes")
fixed='__debug__' in Path('src/verify.py').read_text()
print('fixed',fixed)
def run(args,cwd='.',env=None):
    cp=sp.run([sys.executable,*args],cwd=cwd,env=env,capture_output=True,text=True)
    return cp.returncode,'PASS' in cp.stdout,cp.stderr.strip().splitlines()[-1:] or ['']
if fixed:
    for f in sorted(Path('src').glob('*.py')):
        for flag in ('-O','-OO'):
            rc,passmsg,cause=run([flag,f.name,'256'],cwd='src')
            if not rc or passmsg or 'optimization' not in cause[0]:raise ValueError((f,flag,rc,passmsg,cause))
        print(f,'reject -O and -OO before checks or writes')
    if run(['src/verify.py'],env={**os.environ,'PYTHONOPTIMIZE':'1'})[:2]!=(1,False): raise ValueError('env')
    print('PYTHONOPTIMIZE=1 rejected')
if run(['src/verify.py'])[:2]!=(0,True):raise ValueError('nominal')
manifest=Path('SHA256SUMS')
seal=manifest.read_text()
def attack(label,name,old,new,reseal=True,allhosts=False):
    files=[Path(name)] if not allhosts else [Path('logs/'+h+'.log') for h in ('arm','x86a','x86b')]
    backup={p:p.read_text() for p in files}
    try:
        table=seal
        for p,s in backup.items():
            if old not in s:raise ValueError(old)
            t=s.replace(old,new)
            p.write_text(t)
            table=table.replace(hashlib.sha256(s.encode()).hexdigest(),hashlib.sha256(t.encode()).hexdigest())
        if reseal:manifest.write_text(table)
        for flags in ([],['-O']):
            rc,passed,err=run([*flags,'src/verify.py'])
            print(label,flags,'exit',rc,'PASS printed',passed,err)
            if fixed and (not rc or passed):raise ValueError(label)
    finally:
        manifest.write_text(seal)
        for f,s in backup.items():f.write_text(s)
attack('bad digest','DISCOVERY.md','cap','boundary',False)
attack('custom axiom','logs/Cap.log','propext','notAllowed')
attack('empty axiom array','logs/Cap.log','[propext, Classical.choice, Quot.sound]','')
attack('lost status','logs/Cap.log','status 0','status 1')
attack('duplicate mode','logs/arm.log','(3, 2)','(2, 2)')
attack('lost modulus','logs/arm.log','k_mid','k_fake')
attack('global wrong sign','','-0.001453499595904306969','0.001453499595904306969',allhosts=True)
attack("global wrong norm","","1.33333333333","1.33333333334",allhosts=True)
attack('global wrong width','','3.50203e-23','3.50203e-11',allhosts=True)
attack('raw log mismatch','logs/arm.log','3.50203e-23','3.50204e-23')
p=Path('src/even.jsonl')
data=p.read_text()
try:
    p.write_text(data.replace('[2, 2, 0, 3]', '[2, 2, 0, 9]',1))
    for flags in ([],['-O']):
        rc,msg,why=run([*flags,'replay.py','256'],cwd='src')
        print('PDE coefficient mutation',flags,rc,msg,why)
        if fixed and (not rc or msg):raise ValueError('PDE attack')
finally:p.write_text(data)
print('complete')
