"""Rebuild the ball checks and two single-sign or threshold controls, with no network calls."""
import os,subprocess as sp, tempfile,sys,shlex
from pathlib import Path
assert __debug__
units=['cone','shear','edge_flux','flux','shot']
flags=shlex.split(os.environ.get('CXXFLAGS',''))
if sys.platform=='darwin' and not flags:
    prefix=sp.check_output(['brew','--prefix'],text=True).strip()
    flags=['-I'+prefix+'/include','-L'+prefix+'/lib']
def run(test,change=None):
    with tempfile.TemporaryDirectory() as d:
        for p in (Path(test+'.cpp'),Path('balls.hpp'),Path('transfer.hpp')):
            s=p.read_text()
            if change and change[0]==p.name:
                _,a,b,err=change
                assert s.count(a)==1
                s=s.replace(a,b)
            (Path(d)/p.name).write_text(s)
        sp.run([os.environ.get('CXX','c++'),'-O2','-std=c++20',*flags,test+'.cpp','-lflint','-lgmp','-lmpfr','-o','solve'],cwd=d,check=True)
        p=sp.run(['./solve'],cwd=d,capture_output=True,text=True)
        if change:
            assert p.returncode==2 and p.stderr.strip()=='unproved: '+err,(p.returncode,p.stderr)
            print('rejected',test,err,flush=True)
        else:
            assert p.returncode==0 and not p.stderr and 'Arb bits 640' in p.stdout and p.stdout.endswith(' PASS\n')
            print(p.stdout,end='',flush=True)
if __name__=='__main__':
    if '--negative' not in sys.argv:
        for u in units:run(u)
    run('shot',('transfer.hpp','k5*y.h+5*y.j/k5','k5*y.h-5*y.j/k5','center cancellation'))
    run('flux',('flux.cpp','radius=B(169)/1000','radius=B(161)/1000','arc positivity'))
