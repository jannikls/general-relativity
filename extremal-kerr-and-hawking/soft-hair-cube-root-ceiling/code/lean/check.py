"""Use the active Lean toolchain in a mathlib environment."""
import os,subprocess as sp,tempfile,re,shutil
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions')
comp=os.environ.get('LEAN','lean')
version=sp.check_output([comp,'--version'],text=True)
assert '4.37.1' in version
print(version.strip())
base=Path(__file__).resolve().parent
env=[str(Path(p).resolve()) for p in os.environ.get('LEAN_PATH','').split(os.pathsep) if p]
with tempfile.TemporaryDirectory() as d:
    before=Path.cwd()
    for f in base.glob('*.lean'):shutil.copyfile(f,Path(d)/f.name)
    os.environ['LEAN_PATH']=os.pathsep.join([d]+env)
    os.chdir(d)
    try:
        for mod,n,k in [('Coupled',30,30),('Poisson',24,17),('SoftMemory',18,7),('Ceiling',30,11)]:
            run=sp.run([comp,'-j4','-DwarningAsError=true','-o',mod+'.olean',mod+'.lean'],stdout=sp.PIPE,stderr=sp.STDOUT,text=True,timeout=240)
            print(run.stdout,flush=True)
            ax=re.findall(r"^'([^']+)' depends on axioms: \[(.*?)\]",run.stdout,re.M)
            assert run.returncode==0 and len(set(a for a,b in ax))==n and all(set(b.split(', '))<={'propext','Quot.sound','Classical.choice'} for a,b in ax), (mod,len(ax),run.returncode)
            print(mod,n,'axiom lists OK')
            name='Neg'+mod+'.lean'
            bad=sp.run([comp,'-j4',name],stdout=sp.PIPE,stderr=sp.STDOUT,text=True,timeout=240)
            if bad.returncode!=1: print(bad.stdout,flush=True)
            assert bad.returncode==1
            errors=[int(i) for i in re.findall(r'^'+name+r':(\d+):\d+: error',bad.stdout,re.M)]
            labels={}
            for i,line in enumerate(Path(name).read_text().splitlines(),1):
                if line.startswith('namespace Mut_'):
                    start=i
                if line.startswith('end Mut_'):
                    labels[line[8:]]=[e for e in errors if start<e<i]
            print('REJECTIONS',mod,labels,flush=True)
            assert len(labels)==k and all(labels.values())
            print('PASS',mod,n,'checked',k,'mutants rejected',flush=True)
    finally:
        os.chdir(before)
