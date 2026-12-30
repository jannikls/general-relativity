#!/usr/bin/env python3
"""Verify the finite certificates from the archive itself."""
import argparse,hashlib,os,subprocess,sys,tempfile,shlex
from pathlib import Path
if not __debug__:raise SystemExit('Use Python with assertions enabled.')
os.chdir(Path(__file__).resolve().parent)
def integrity():
    rows=Path('SHA256SUMS').read_text().splitlines()
    manifest={p:d for d,p in (s.split('  ',1) for s in rows)}
    files={str(p) for p in Path('.').rglob('*') if p.is_file() and str(p)!='SHA256SUMS' and '__pycache__' not in p.parts}
    assert len(manifest)==len(rows) and set(manifest)==files,files^set(manifest)
    for p,d in manifest.items():
        assert not Path(p).is_symlink() and hashlib.sha256(Path(p).read_bytes()).hexdigest()==d,p
    print(len(manifest),'file hashes verified',flush=True)
def run(script,*args):
    subprocess.run([sys.executable,'-B',script,*args],check=True)
def cpp():
    cc=shlex.split(os.environ.get('CXX','c++'))
    flags=shlex.split(os.environ.get('CPPFLAGS',''))
    libs=shlex.split(os.environ.get('LDFLAGS',''))
    with tempfile.TemporaryDirectory() as work:
        for name in ['extended','memory','strands','wilson','iterate']:
            print('Building and running',name,flush=True)
            exe=str(Path(work)/name)
            subprocess.run([*cc,'-std=c++20','-O3',*flags,'cert/'+name+'.cpp','-o',exe,*libs,
                           *(['-lflint'] if name=='wilson' else [])],check=True)
            if name=='iterate':
                run('cert/iterate.py',exe)
                continue
            for bits in (['256','512'] if name=='wilson' else ['']):
                output=subprocess.check_output([exe]+([bits] if bits else []))
                assert output==Path('logs',name+bits+'.log').read_bytes(),(name,bits)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true',help='Regenerate C++ outputs and a second finite table.')
    args=parser.parse_args()
    integrity()
    if args.rebuild:cpp()
    run('cert/endpoints.py')
    run('cert/recombine.py')
    run('cert/printed.py')
    run('lean/check.py')
    integrity()
    print('PASS', 'regeneration and offline checks' if args.rebuild else 'offline checks')
