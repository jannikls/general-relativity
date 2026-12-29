if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
import os, platform, shutil, subprocess, sys, tempfile, hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'python'))
from grproof import verify_kit
import flint, sympy as sp

def same(file,expected):
    data=file.read_bytes()
    if data!=expected.read_bytes():raise ValueError('comparison failed',file)
    print('MATCH',file.name,hashlib.sha256(data).hexdigest(),flush=True)

def py(path,*args,out=None):
    cmd=[sys.executable,'-Bu',*args]
    print(path.name,*args,flush=True)
    if out:
        data=subprocess.check_output(cmd,cwd=path)
        out.write_bytes(data)
        print(data.decode(),flush=True)
    else:subprocess.run(cmd,cwd=path,check=True)

def cpp(path,file,*args):
    prefix=os.getenv('FLINT_PREFIX','/opt/homebrew' if sys.platform=='darwin' else '/usr')
    for exe,opts in [('release',['-O2']),('checked',['-O1','-fsanitize=address,undefined','-ftrapv',
                       '-fno-omit-frame-pointer','-fno-sanitize-recover=all'])]:
        print(file,exe,*opts,flush=True)
        cmd=[os.getenv('CXX','clang++'),'-std=c++20','-Wall','-Wextra','-Werror','-pthread',
             '-I'+str(root/'include'),'-isystem',prefix+'/include','-L'+prefix+'/lib',
             *opts,file,'-o',exe,'-lflint','-lmpfr','-lgmp']
        subprocess.run(cmd,cwd=path,check=True)
        out=path/(exe+'.txt')
        out.write_bytes(subprocess.check_output([path/exe,*args],cwd=path))
        same(out,root/path.name/'certificate.txt')
    shutil.copyfile(out,path/'certificate.txt')

def replay(base):
    print(platform.system(),platform.machine(),sys.version.split()[0],flint.__version__,sp.__version__)
    t,r,u,p=sp.symbols('t r u p')
    g=sp.diag(-1-r*r,1/(1+r*r),r*r/(1-u*u),r*r*(1-u*u))
    assert (verify_kit.ricci(g,(t,r,u,p))+3*g).applyfunc(sp.simplify)==sp.zeros(4)
    print('AdS Ricci PASS')
    a,b,c=[base/d for d in ['cubic','standing','conformal']]
    for path in (a,b,c):
        path.mkdir()
        for f in (root/path.name).iterdir():
            if f.suffix in ('.py','.cpp'):shutil.copyfile(f,path/f.name)
    def compare(path,files):
        for f in files.split():same(path/f,root/path.name/f)
    def cubic():
        py(a,'ads4_vac_covariant.py',os.getenv('WORKERS','6'),'tensor.tsv')
        py(a,'prepare.py')
        py(a,'metric_checks.py')
        compare(a,'tensor.tsv input.inc geon_h2.json')
        py(a,'onset.py',out=a/'jets.txt')
        compare(a,'jets.txt')
        cpp(a,'ads4_cert.cpp')
        py(a,'check_results.py')
    def standing():
        py(b,'jordan_split.py')
        compare(b,'coefficients.tsv homogeneous.tsv metric.dat tests.dat')
        py(b,'sympy_check.py')
        cpp(b,'ads4_o4_cert.cpp','metric.dat','tests.dat')
        py(b,'fifth.py')
        compare(b,'fifth.dat')
    def conformal():
        for name in 'ABD':
            py(c,'run.py',name)
            if name!='D':py(c,'charges.py',name)
        py(c,'fourth.py')
        py(c,'endpoint.py')
        py(c,'certify.py',out=c/'result.txt')
        compare(c,'A.json B.json A2.json B2.json D2.json fourth.json A.out B.out result.txt')
        py(c,'helical.py')
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda f:f(),[cubic,standing,conformal]))
    for job in ['match','mixed','basis_check','probe_check','check_fifth']:
        py(c,job+'.py')
    print('PASS full offline replay')

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as td:
        os.environ.update(TMPDIR=td,CLANG_MODULE_CACHE_PATH=td+'/cache',
                          XDG_CACHE_HOME=td,PYTHONDONTWRITEBYTECODE="1")
        replay(Path(td))
