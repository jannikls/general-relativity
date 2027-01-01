if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Exercise every Python entry point, including this script, and the actual secant function."""
import ast,sys,subprocess
from pathlib import Path
here=Path(__file__).resolve().parent
scripts=sorted(here.rglob('*.py'))
for entry in scripts:
    for mode in ('-O','-OO'):
        run=subprocess.run([sys.executable,'-B',mode,entry],capture_output=True,text=True,timeout=10)
        assert run.returncode==1 and run.stderr.strip()=='Certificate checks require Python without -O or -OO',(entry,mode,run)
    print(entry.relative_to(here),'-O and -OO refused')
tree=ast.parse((here/'flux/src/scan.py').read_text())
node,=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='zero']
ns={}
exec(compile(ast.Module(body=[node],type_ignores=[]),'scan.py','exec'),ns)
assert ns['zero'](lambda x:x-1,0.,2.)[:2]==(1.,0.)
try:
    ns['zero'](lambda x:x*x+1.,0.,2.)
except ArithmeticError as err:
    assert err.args[0][0]=='unconverged secant'
    print('Nonconvergent secant raised ArithmeticError after 12 steps')
else:
    raise AssertionError('unconverged secant accepted')
print(len(scripts),'entry points,',2*len(scripts),'optimization refusals')

