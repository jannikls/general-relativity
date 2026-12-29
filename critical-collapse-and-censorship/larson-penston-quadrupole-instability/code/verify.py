"""Reproduce the polar instability checks from this directory alone."""
import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
import argparse, hashlib, os, re, subprocess, tempfile
from pathlib import Path
from panel_check import compare
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
def require(ok,msg):
    if not ok: raise ValueError(msg)
def manifest():
    recorded={}
    for line in Path('MANIFEST.sha256').read_text().splitlines():
        digest,name=line.split('  ',1)
        require(name not in recorded,'duplicate path')
        recorded[name]=digest
    for name in recorded:
        p=Path(name)
        require(not p.is_symlink() and hashlib.sha256(p.read_bytes()).hexdigest()==recorded[name],name)
    require(set(recorded)=={p.as_posix() for p in Path('.').rglob('*') if p.is_file() and p.name!='MANIFEST.sha256' and '__pycache__' not in p.parts},'inventory')
    print('PASS inventory',len(recorded))
def coverage():
    source=Path('ori_piran_cert.cpp').read_text()
    boundaries=list(map(int,re.search(r'int bounds\[\]=\{([0-9,]+)\}',source)[1].split(',')))
    ref=Path('certificate.txt').read_bytes()
    print(compare(ref,Path('records/release.txt').read_bytes(),Path('records/sanitize.txt').read_bytes()))
    require(len(boundaries)==49,'panel count')
    for i,(l,r) in enumerate(zip(boundaries,boundaries[1:])):
        require(f'panel {i} [{l},{r}]/1000000 '.encode() in ref,'panel labels')
        z=4096 if i<7 else max(70,(560000+l-1)//l)
        require((i<7 or l*z>480000) and r*z<1000000,'entry radius')
    require(b'[29974483148154816,29974483148154817]e-16 [-13411172805800462,-13411172805800461]e-16' in ref.splitlines()[1],'anchor input')
    print('PASS source knots, entry radii, anchor input')
    return ref
def run(args,cwd,**kw):
    return subprocess.run(args,cwd=cwd,check=True,**kw)
def symbolic(temp):
    def py(f,**kw):
        return run([sys.executable,'-B',str(ROOT/(f+'.py'))],temp,**kw)
    for f in ('ori_piran_matched_raw','gmg_fluid_raw','background_bridge','bridge','native_algebra'):
        py(f)
    with (temp/'raw.log').open('wb') as out:py('phase1_raw',stdout=out)
    py('coordinate_euler')
    faces=py('box256',stdout=subprocess.PIPE).stdout
    require(faces==Path('records/box256.log').read_bytes(),'independent face enclosures')
    print(faces.decode(),end='')
def compile_cpp(temp,name,sanitize=False):
    pf=os.getenv('FLINT_PREFIX','/opt/homebrew' if sys.platform=='darwin' else '/usr')
    flags=['-O1','-fsanitize=address,undefined','-ftrapv','-fno-sanitize-recover=all','-fno-omit-frame-pointer'] if sanitize else ['-O2']
    if sys.platform.startswith('linux'):flags+=['-no-pie']
    binary=temp/name
    run([os.getenv('CXX','c++'),'-std=c++20','-Wall','-Wextra','-Werror','-pthread','-I'+str(ROOT/'include'),'-isystem',pf+'/include','-L'+pf+'/lib',*flags,str(ROOT/(name+'.cpp')),'-lflint','-lmpfr','-lgmp','-o',str(binary)],temp)
    return binary
def native(temp,ref,full,sanitize):
    os.environ.update(CLANG_MODULE_CACHE_PATH=str(temp/'cache'),ASAN_OPTIONS='quarantine_size_mb=32:halt_on_error=1',UBSAN_OPTIONS='halt_on_error=1')
    run([compile_cpp(temp,'anchor',sanitize)],temp)
    exe=compile_cpp(temp,'ori_piran_cert',sanitize)
    if not full:
        run([exe,'-2'],temp)
        print('PASS native transfer, barriers and Newtonian contour. Pressure records checked offline.')
        return
    parts=[]
    for j in range(16):
        data=run([exe,str(j)],temp,stdout=subprocess.PIPE).stdout
        parts.append(data)
        require(ref.startswith(b''.join(parts)),f'shard {j}')
        print('PASS shard',j,flush=True)
    require(b''.join(parts)==ref,'native byte comparison')
    print('PASS complete native replay',hashlib.sha256(ref).hexdigest())
def diagnostics(temp):
    run([sys.executable,'-B',str(ROOT/'shooting.py')],temp)
    from trace_modes import scan
    from itertools import islice
    samples=[tuple(map(float,l.split())) for l in Path('records/samples.tsv').read_text().splitlines()]
    result=list(islice(scan(44),2,46))
    require(len(samples)==len(result)==44,'sample count')
    for (q,s),(_,p,t,*_) in zip(samples,result):
        require(p==q and abs(s-t)<1.e-7,'illustrative collocation')
    print('PASS numerical comparisons only')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    for arg in ('verify-only','full','sanitize','diagnostics'):
        modes.add_argument('--'+arg,action='store_true')
    opt=parser.parse_args()
    manifest()
    ref=coverage()
    if opt.verify_only:
        print('Recorded certificates only. No numerical proof re-executed.')
    else:
        with tempfile.TemporaryDirectory() as d:
            temp=Path(d)
            if opt.diagnostics: diagnostics(temp)
            else:
                symbolic(temp)
                native(temp,ref,opt.full or opt.sanitize,opt.sanitize)
        manifest()
