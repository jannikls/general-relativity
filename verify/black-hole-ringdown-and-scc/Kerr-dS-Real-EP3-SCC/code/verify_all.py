"""Rebuild checked outputs from source and text seeds. Run python3 -B verify_all.py."""
if not __debug__: raise RuntimeError("no optimization")
import ast,sys,subprocess,os,hashlib
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
sys.dont_write_bytecode=True
from proof import flint,ctx
import scipy,sympy,numpy
with open('verification.log','w') as log:
    def emit(*args):
        print(*args,flush=True)
        print(*args,file=log,flush=True)
    emit('Python',sys.version,'SymPy',sympy.__version__,'SciPy',scipy.__version__,'NumPy',numpy.__version__)
    emit('python-flint',flint.__version__,'bits',ctx.prec)
    for name in ['model','proof','certify','arms','modes','tracks']:
        tree=ast.parse(Path(name+'.py').read_text())
        assert not any(isinstance(v,ast.Constant) and isinstance(v.value,(float,complex)) for v in ast.walk(tree))
        assert not any(isinstance(v,ast.Call) and isinstance(v.func,ast.Name) and v.func.id in ('float','complex') for v in ast.walk(tree))
    emit('PASS arithmetic source literal checks')
    test=subprocess.run([sys.executable,'-B','-O','proof.py'],capture_output=True,text=True)
    assert test.returncode and 'RuntimeError: no optimization' in test.stderr
    emit('PASS optimized interpreter refused')
    for name in ['derive','identities','metric','barrier','certify','arms','modes','tracks','shoot','raw60','raw68','raw','loop','figures']:
        emit('Running',name)
        with open(name+'.log','w') as f:
            args={'raw60':['raw.py','60','222'],'raw68':['raw.py','68','241']}.get(name,[name+'.py'])
            p=subprocess.run([sys.executable,'-B','-u',*args],stdout=f,stderr=subprocess.STDOUT)
        output=Path(name+'.log').read_text()
        log.write(output)
        if p.returncode:raise RuntimeError(output[-1500:])
        emit('PASS',name)
    for path in sorted([*Path('.').glob('*.py'),*Path('.').glob('*.csv'),*Path('.').glob('*.svg')]):
        print(hashlib.sha256(path.read_bytes()).hexdigest(),path,file=log)
    emit('PASS two real cubic enclosures, complex-loop estimates, 16 doubles, 72 simple witnesses, independent numerical shooting and figures.')
    emit('The high-m analytic proof and priority review require human evaluation.')
