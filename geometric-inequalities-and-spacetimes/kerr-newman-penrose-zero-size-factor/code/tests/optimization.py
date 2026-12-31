"""Check startup guards and a deliberately corrupted Maxwell polynomial."""
if not __debug__:raise SystemExit("Assertions required")
import os,subprocess,sys
from pathlib import Path
src=Path('src/poynting.py').read_text()
assert src.count('2*e2*r0*h')==1
bad=src.replace('2*e2*r0*h','3*e2*r0*h')
def reject(args,needle,env=None):
    trial=subprocess.run([sys.executable,'-B']+args,env=env,capture_output=True,text=True)
    assert trial.returncode==1 and needle in trial.stderr and ' PASS ' not in trial.stdout,trial
reject(['-c',bad],'AssertionError')
print('Ordinary Python rejects the altered Maxwell multiplier')
for flag in (['-O'],['-OO'],[]):
    env=os.environ.copy()
    if not flag:env['PYTHONOPTIMIZE']='1'
    reject(flag+['-c',bad],'requires Python assertions',env)
    for target in ('profiles','domain','legacy','poynting','check'):
        reject(flag+['src/'+target+'.py'],'requires Python assertions',env)
    print(flag[0] if flag else 'PYTHONOPTIMIZE=1','rejected by all five entry points and by the altered program')
print('Optimization checks PASS')
