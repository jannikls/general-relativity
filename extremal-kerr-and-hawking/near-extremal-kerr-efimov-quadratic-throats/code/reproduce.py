"""Rebuild one or more C++ solvers in scratch storage and check their output."""
from pathlib import Path
import argparse, os, platform, re, shlex, shutil, subprocess as sp, sys, tempfile
if not __debug__:raise SystemExit('Python assertions required')
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'independent'))
sys.dont_write_bytecode=True
from records import suites
choices=['band','coframe','seed',*suites,'arc','radial','driftcheck','finite','warm','resolve']
def clean(text):
    return [s for s in text.splitlines() if s and not s.startswith(('RUN ','time ','newton ','test '))]
def archive(job,host):
    if job in ('band','coframe'):
        prefix='band/other' if job=='coframe' else 'band'
        data=(root/prefix/'evidence'/(host+'.log')).read_text()
        return '\n'.join(re.findall('^BITS .*?^COMPLETE$',data,re.M|re.S)[:2])
    if job in suites or job=='seed':
        name=('' if job=='src' else job+'-')+host+'.log'
        data=(root/'law/evidence'/name).read_text()
        return data.split('BUILD release -O3 -ftrapv\n')[1].split('BUILD checked')[0]
    ev=root/'independent/evidence'
    if job=='resolve':
        names='ab' if host=='studio' else 'c'
        data=[(ev/('resolved-'+name+'.log')).read_text().splitlines() for name in names]
        return '\n'.join([data[0][0],*[x for d in data for x in d[1:-2]],'DONE'])
    data=(ev/(job+'-'+host+'.log')).read_text()
    if job=='warm':return data
    return data.split('RUN 256\n')[1].split('END '+job)[0]
def compare(job,text):
    results=clean(text)
    assert results,job
    for host in ['hetzner3','studio']:
        expected=clean(archive(job,host))
        if job=='resolve':
            results=results[:1]+sorted(results[1:-1])+results[-1:]
            expected=expected[:1]+sorted(expected[1:-1])+expected[-1:]
        if results==expected:
            print('PASS',job,len(results),'records, reference',host,file=sys.stderr)
            return
    raise ValueError(job+' differed from both recorded configurations. Inspect the captured intervals and FLINT version.')
def execute(job,d):
    env=dict(os.environ,TMPDIR=str(d)+os.sep,OMP_NUM_THREADS='1',NT='1',VECLIB_MAXIMUM_THREADS='1',
             OPENBLAS_NUM_THREADS='1',BLIS_NUM_THREADS='1',FLINT_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    def run(argv,**kw):
        return sp.run(argv,check=True,cwd=d,env=env,**kw)
    source='main.cpp'
    if job in suites or job=='seed':src=root/'law'/job
    elif job=='band':src=root/'band/src'
    elif job=='coframe':
        src=root/'band/other'
        source='independent.cpp'
    else:
        src=root/'independent/src'
        source=job+'.cpp'
    for f in src.iterdir():
        if f.is_file():shutil.copyfile(f,d/f.name)
    if src==root/'independent/src':
        shutil.copyfile(root/'law/src/roots.txt',d/'roots.txt')
        (d/'solver.hpp').write_text((d/'radial.cpp').read_text().split('int main(')[0])
        if job=='resolve':run([sys.executable,'-B','resolve.py'])
    opt=['-O3','-std=c++17','-ffp-contract=off','-ftrapv']
    if job=='band':opt=['-std=c++17','-Wall','-Wextra','-O3','-DNDEBUG']
    if platform.system()=='Darwin':opt+=['-I/opt/homebrew/include','-L/opt/homebrew/lib']
    opt+=shlex.split(env.get('CPPFLAGS',''))+shlex.split(env.get('LDFLAGS',''))
    run([env.get('CXX','clang++'),*opt,source,'-lflint','-lmpfr','-lgmp','-o','probe'])
    args=[[bits,*a.split()] for bits in ['256','512'] for a in suites.get(job,[''])]
    if job=='resolve':args=['0.5 2.3 1.0 2.0 1.4 1.4366'.split()]
    if job=='seed':args=[[]]
    out=''
    for arguments in args:
        result=run(['./probe',*arguments],stdout=sp.PIPE,text=True).stdout
        print(result,end='',flush=True)
        out+=result
    compare(job,out)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('jobs',choices=[*choices,'all'],nargs='+')
    jobs=parser.parse_args().jobs
    for job in choices if 'all' in jobs else jobs:
        with tempfile.TemporaryDirectory() as work:execute(job,Path(work))
