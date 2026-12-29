"""Fresh compilation and kernel replay, or validation of a prior transcript."""
import os, re, sys, hashlib, subprocess, tempfile
from pathlib import Path
src=Path(__file__).resolve().parent
os.chdir(src)
os.environ.update(LEAN_NUM_THREADS="2",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",GRPROOF_LOCAL_MAX_THREADS="2",MODAL_PROFILE="personal")
pin=re.search('rev = "(.*?)"',Path('lakefile.toml').read_text())[1]
sha=lambda b:hashlib.sha256(b).hexdigest()
units={p.stem:p.read_text() for p in src.glob('*.lean')}
order=[]
names=[]
while len(order)<len(units):
    available=[m for m,s in units.items() if m not in order and set(re.findall(r'^import (\w+)',s,re.M))<=set(order+['Mathlib'])]
    assert available
    order+=sorted(available)
for m in order:
    s=units[m]
    assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',s)
    names += [m+'.'+n for n in re.findall(r'^theorem (\S+)',s,re.M)]
assert len(names)==len(set(names))==161 and len(order)==17
query=''.join('import '+m+'\n' for m in order)+''.join('#print axioms '+n+'\n' for n in names)
def check(log):
    assert 'version 4.37.1,' in log and 'mathlib '+pin in log
    assert re.findall('^BUILT (.*)',log,re.M)==[m+' '+sha(units[m].encode()) for m in order]
    assert 'QUERY '+sha(query.encode()) in log
    ax=re.findall(r"^'([^']+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)",log,re.M)
    assert sorted(n for n,v in ax)==sorted(names)
    assert all(set(v.split(', '))<={'','propext','Classical.choice','Quot.sound'} for n,v in ax)
    assert sorted(re.findall('^replaying (.*)',log,re.M))==sorted(order) and 'KERNEL RC=0' in log
    print('Verified',len(names),'named theorems in',len(order),'modules')
def call(*cmd):
    p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if p.returncode: print(p.stdout);raise SystemExit(p.returncode)
    return p.stdout
if not __debug__:raise SystemExit('Enable Python assertions')
if '--recorded' in sys.argv: check(Path('transcript.txt').read_text());sys.exit()
lib=Path(os.environ.get('MATHLIB_DIR','.lake/packages/mathlib'))
assert call('git','-C',lib,'rev-parse','HEAD').strip()==pin
out=call('lean','--version')+'mathlib '+pin+'\n'
assert 'version 4.37.1,' in out
with tempfile.TemporaryDirectory() as work:
    os.environ['LEAN_PATH']=work+os.pathsep+os.environ.get('LEAN_PATH','')
    for m in order:
        msg=call('lean','-j2','-o',str(Path(work)/(m+'.olean')),m+'.lean')
        if msg.strip(): print(msg,file=sys.stderr)
        out+='BUILT '+m+' '+sha(units[m].encode())+'\n'
        print('Built',m,file=sys.stderr,flush=True)
    f=Path(work)/'Queries.lean';f.write_text(query)
    out+='QUERY '+sha(query.encode())+'\n'+call('lean','-j2',f)
    out+=call('leanchecker','--verbose',*order)+'KERNEL RC=0\n'
    print(out,end='')
    check(out)
