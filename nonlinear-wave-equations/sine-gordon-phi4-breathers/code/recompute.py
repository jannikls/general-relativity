"""Generate fresh ball arithmetic records and rerun exact tests on the new geometry."""
import sys,os,subprocess,tempfile,shutil
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",GRPROOF_LOCAL_MAX_THREADS="2", MODAL_PROFILE="personal")
root=Path(__file__).resolve().parent
def run(exe,args):
    return subprocess.check_output([exe,*args],cwd=root)
def compile_all(work):
    pref=os.getenv("FLINT_PREFIX")
    flags=['-isystem',pref+'/include','-L'+pref+'/lib'] if pref else []
    for stem in ('cert/sine','cert/moments','cert/geometry/producers','shot/third','shot/tail'):
        subprocess.run([os.environ.get('CXX','c++'),'-O2','-std=c++20','-pthread','-Icert/geometry/include',*flags,stem+'.cpp','-lflint','-lmpfr','-lgmp','-o',work/Path(stem).name],cwd=root,check=True)
def jobs():
    for k in range(3):
        for job in ['r%d%d'%(k,j) for j in range(3)]+['a%d'%k,'b%d'%k]:
            yield ('producers' if k<2 else 'third',job)
    for k in range(48):
        for key in 'sg':yield 'producers',key+str(k)
    for k in range(32):
        yield 'third','g'+str(k)
        yield 'tail',str(k)
def produce(work,raw):
    for stem,job in jobs():
        print('Computing',stem,job,flush=True)
        (raw/(stem+'-'+job)).write_bytes(run(work/stem,[job]))
def reduce(raw,dest):
    old=dest/'cert/geometry'
    third=dest/'shot/records'
    old.mkdir(parents=True,exist_ok=True)
    third.mkdir(parents=True,exist_ok=True)
    for path in ['cert/geometry/shoot.hpp','shot/shoot.hpp']:
        shutil.copyfile(root/path,dest/path)
    shutil.copytree(root/'check',dest/'check',dirs_exist_ok=True)
    tables={k:[] for k in ['bounds.txt','leaves.tsv','columns.tsv']}
    for stem,job in jobs():
        data=(raw/(stem+'-'+job)).read_bytes()
        if stem=='producers':
            for line in data.splitlines(keepends=True):
                key={b'leaf':'leaves.tsv',b'column':'columns.tsv'}.get(line.split()[0],'bounds.txt')
                tables[key].append(line)
        else:
            (third/((('s' if stem=='tail' else '')+job)+'.tsv')).write_bytes(data)
    for k,v in tables.items():(old/k).write_bytes(b''.join(v))
    subprocess.run([sys.executable,'-B','geometry.py'],cwd=dest/'check',check=True)
    subprocess.run([sys.executable,'-B','-c','import records as r; base=r.Path(".."); r.intervals.transversality(); r.strides(base); r.centers(r.tabulated(base))'],cwd=dest/'check',check=True)
    print('PASS 175 geometry jobs and complete rational coverage')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        work=Path(d)
        compile_all(work)
        for job in ['sine','displayed','shifted']:
            output=run(work/'sine',[]) if job=='sine' else run(work/'moments',[job])
            assert output==(root/'cert/records'/(job+'.tsv')).read_bytes(),job
            print('PASS identical arithmetic output',job,flush=True)
        if '--constants' not in sys.argv:
            produce(work,work)
            reduce(work,work/'fresh')
