"""Check the supplied computations or regenerate the C++ logs in a temporary directory."""
import os,sys,hashlib,subprocess as sp, tempfile,shlex,argparse
from pathlib import Path
if not __debug__ or sys.version_info<(3,11):raise SystemExit('Use Python 3.11+ with assertions enabled')
os.chdir(Path(__file__).resolve().parent)
def manifest():
    rows=[]
    for p in sorted(Path('.').rglob('*')):
        if '__pycache__' in p.parts or '.git' in p.parts or str(p)=='SHA256SUMS':continue
        assert not p.is_symlink()
        if p.is_file():rows.append(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n')
    assert ''.join(rows)==Path('SHA256SUMS').read_text()
    print(len(rows),'manifest entries OK',flush=True)
def cpp(rebuild):
    with tempfile.TemporaryDirectory() as d:
        for name in ('bridge','returns','slab','gaussian','rectangles','mesh'):
            exe=Path(d).resolve()/name
            if rebuild:
                opts=lambda k:shlex.split(os.environ.get(k,''))
                sp.run([os.environ.get('CXX','clang++'),'-O3','-std=c++20','-ftrapv',*opts('CPPFLAGS'),'cert/'+name+'.cpp','-o',exe,*opts('LDFLAGS'),'-lflint','-lmpfr','-lgmp'],check=True)
            data=Path('logs/'+name+'256.log').read_bytes()
            assert data.endswith((name+' OK\n').encode())
            assert data==Path('logs/'+name+'512.log').read_bytes()
            if rebuild:
                for bits in ('256','512'):
                    assert sp.check_output([exe,bits])==data,(name,bits)
            print(name,'regenerated' if rebuild else 'stored logs agree',flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true',help='compile and run all six C++ programs at both precisions')
    args=parser.parse_args()
    for x in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):os.environ[x]='1'
    manifest()
    cpp(args.rebuild)
    for name in ['lean/check','cert/recompute','cert/history','cert/recount','cert/diagonalize','cert/positions','cert/stress','cert/printed']:
        print('Running',name,flush=True)
        sp.run([sys.executable,'-B',name+'.py'],check=True)
    manifest()
    print('All checks passed')
