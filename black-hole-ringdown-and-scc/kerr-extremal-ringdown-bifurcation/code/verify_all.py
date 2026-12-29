"""Kerr quadrupole proof replay."""
if not __debug__: raise RuntimeError('Proof requires assertions. Remove -O and -OO')
import ast,sys,subprocess
from pathlib import Path
def run():
    assert sys.dont_write_bytecode and Path.cwd()==Path(__file__).resolve().parent
    for p in sorted(Path.cwd().glob('*.py')):
        for node in ast.walk(ast.parse(p.read_text())):
            if isinstance(node,ast.Constant):assert not isinstance(node.value,(float,complex)),p
            if isinstance(node,ast.BinOp) and isinstance(node.op,ast.Div):
                assert not all(isinstance(t,ast.Constant) and type(t.value) is int
                               for t in (node.left,node.right)),(p,node.lineno)
            if isinstance(node,ast.Call) and isinstance(node.func,ast.Name):assert node.func.id not in ('float','complex'),p
        print('AST',p.name)
    import hashlib
    for row in Path('INPUTS.sha256').read_text().splitlines():
        digest,name=row.split('  ')
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest,name
    print('Continuation inputs match recorded digests')
    subprocess.run(['sh','build.sh'],check=True)
    import algebra,scan,teukolsky_anchor,qnm_benchmark
    teukolsky_anchor.run()
    algebra.run()
    print('FLINT',scan.lib.version().decode(),'python-flint',scan.flint.__version__,scan.flint.__file__,flush=True)
    qnm_benchmark.run()
    for m in (1,2):
        A,z=scan.crit(m)
        print('critical',m,'A',A.str(22),'z',z.str(22))
    from math import factorial
    t=2*scan.I
    for j in range(7):
        c=abs(((-t).log()*(-2*z)).exp()*scan.pair(t,-z)/scan.pair(t,z)*(2*z-j).rgamma()/factorial(j))
        print('limiting correction at pole',j,c.str(12))
        assert scan.R('4e-6')<c<scan.R('.00018')
    print('Checking new charts',flush=True)
    scan.scan()
    for part in ['17','22']:
        subprocess.run([sys.executable,'-B','replay.py',part],check=True)
    import figures
    figures.draw()
    print('PASS')
    print('VERIFIED phase-dependent extremal bifurcation theorem. Fixed-coefficient m=2 power remainder disproved.')
if __name__=='__main__':run()
