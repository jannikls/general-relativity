"""Re-elaborate modules and run statement changes against freshly built imports."""
from pathlib import Path
import tempfile, os, sys, re, subprocess as sp
if not __debug__:raise SystemExit('Enable assertions')
sys.dont_write_bytecode=True
import check
sys.path.insert(0,str(check.ROOT/'checks'))
import probe

def replay():
    files,marks,names=check.generate()
    fs,_,_=probe.files()
    env=dict(os.environ,LEAN_NUM_THREADS='2')
    project=Path.cwd()
    packages=Path(os.environ['MATHLIB_PACKAGES']).resolve()
    rev=sp.check_output(['git','-C',str(packages/'mathlib'),'rev-parse','HEAD'],text=True).strip()
    assert rev==check.REV
    with tempfile.TemporaryDirectory(dir=project) as tmp:
        path=Path(tmp)
        env.update(TMPDIR=tmp,LEAN_PATH=os.pathsep.join([tmp]+[str(p) for p in sorted(packages.glob('*/.lake/build/lib/lean'))]))
        def run(*cmd):
            r=sp.run(cmd,cwd=path,env=env,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
            return [r.returncode,r.stdout]
        for n,b in files.items():(path/n).write_bytes(b)
        code,version=run('lean','--version')
        assert code==0 and '4.37.1' in version,version
        print(version,rev,flush=True)
        def sha(n):return check.sha((path/n).read_bytes())
        logs={}
        for n in files:
            if not n.endswith('.lean'):continue
            opts=[] if n.startswith(('Audit','Negative')) else ['-o',n[:-5]+'.olean']
            logs[n]=run('lean','-j2',*opts,n)
            print(n,logs[n][0],flush=True)
        check.validate(dict(inputs={n:sha(n) for n in files},logs=logs,ranges=marks,version=version,revision=rev))
        logs={}
        for n,text in fs.items():
            (path/n).write_text(text)
            logs[n]=run('lean','-j2',n)
        probe.validate(dict(inputs={n:sha(n) for n in fs},builds={n:sha(n) for n in names},lean=version,results=logs))
        distinct={(k.split('_')[0],a,b) for k,(_,__,a,b,h) in marks.items()}
        distinct.update((k,*v) for k,v in probe.edits.items())
        assert len(distinct)==68
        print('68/68 distinct mutations rejected')
if __name__=='__main__':replay()
