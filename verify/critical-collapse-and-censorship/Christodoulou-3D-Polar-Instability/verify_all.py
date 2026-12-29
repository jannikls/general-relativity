"""Polar mode verification. Run with python3 -B."""
import sys
if sys.flags.optimize or not __debug__:
    raise SystemExit('REFUSED: assertions must be enabled. Remove -O/-OO and PYTHONOPTIMIZE.')
sys.dont_write_bytecode=True
import ast,os,subprocess,tempfile
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
def main():
    sys.stdout.reconfigure(line_buffering=True)
    for flag in ['-O','-OO']:
        result=subprocess.run([sys.executable,'-B',flag,'verify_all.py'],capture_output=True)
        assert result.returncode and b'REFUSED' in result.stderr
        print('Negative control',flag,'refused')
    for p in sorted(Path('.').glob('*.py')):
        for node in ast.walk(ast.parse(p.read_text())):
            if isinstance(node,ast.Constant):assert not isinstance(node.value,(float,complex)),p
    print('No top-level Python float or complex literals')
    import local,flint,sympy,run,certificate,harmonics,project,limit
    print('Python',sys.version.split()[0],'SymPy',sympy.__version__,'python-flint',flint.__version__,'bits',flint.ctx.prec)
    assert flint.ctx.prec==448
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        binary=str(Path(tmp).resolve()/'enclose')
        subprocess.run(['clang++','-std=c++20','-O2','-I/opt/homebrew/include','-L/opt/homebrew/lib',
                        '-Wl,-rpath,/opt/homebrew/lib','enclose.cpp','-lflint','-lgmp','-lmpfr','-pthread','-o',binary],check=True)
        with run.ThreadPoolExecutor(max_workers=1) as pool:
            jobs=pool.submit(run.run,binary)
            certificate.identities()
            certificate.start()
            limit.verify()
            harmonics.verify()
            project.verify()
            jobs.result()
        run.evaluate(binary)
        probe=Path(tmp).resolve()/'probe'
        subprocess.run(['clang++','-std=c++20','-O3','probe.cpp','-o',probe],check=True)
        for out,args in [('approx.csv',[]),('high.csv',['high'])]:
            Path(out).write_bytes(subprocess.check_output([probe,*args]))
        print('Separate exploratory double-precision sweeps regenerated')
    import figures
    figures.draw()
    print('PASS 30 real sign brackets, extreme Weyl tests, quadrupole radial cover and two SVGs. Analytic steps in the manuscript.')
if __name__=='__main__':main()
