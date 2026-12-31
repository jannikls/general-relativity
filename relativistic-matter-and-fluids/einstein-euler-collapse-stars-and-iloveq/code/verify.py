"""Offline driver. Execute in disposable copies so the archive stays unchanged."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent

def require(test, label):
    if not test:
        raise RuntimeError(label)

def integrity():
    count = 0
    for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
        expected, name = line.split('  ', 1)
        p = ROOT / name
        require(p.is_file() and not p.is_symlink() and ROOT in p.resolve().parents, name)
        require(hashlib.sha256(p.read_bytes()).hexdigest() == expected, name)
        count += 1
    print('PASS file checksums', count, flush=True)

def records():
    cert = (ROOT / 'response/certificates.txt').read_bytes()
    require(len(cert.splitlines()) == 53, 'row count')
    digest = hashlib.sha256(cert).hexdigest()
    for arch in ['arm','x86']:
        evidence = (ROOT / 'evidence' / (arch+'.log')).read_text()
        require(evidence.count('SHA256 '+digest)==2, arch)
        for build in ['release','sanitize']:
            require('PASS '+build+' ' in evidence, build)
    evidence = (ROOT / 'evidence/part1.log').read_text()
    for section in ['derive','identities','diagnostics','node','visibility','stars','radiation']:
        require(evidence.count('=== '+section+' exit 0 ===')==1, section)
    print('PASS seven section records and four native digests', flush=True)

def run(args, work):
    env = os.environ.copy()
    for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS']:
        env[name] = '1'
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    env['TMPDIR'] = str(work)
    def python(where, script, *flags):
        print('Running',Path(script).name,*flags,flush=True)
        subprocess.run([sys.executable,'-B','-u',str(script),*flags],cwd=where,env=env,check=True)
    for name in ['collapse','response','checks']:
        shutil.copytree(ROOT/name,work/name,ignore=shutil.ignore_patterns('__pycache__','.build','.DS_Store'))
    a,b,c = (work/k for k in ['collapse','response','checks'])
    if args in ('all','collapse'):
        python(a,'verify_all.py')
        print((a/'results.log').read_text(),flush=True)
        for name in ['ell0.txt','ell2.txt']:
            require((a/name).read_bytes()==(ROOT/'evidence'/name).read_bytes(), name)
        python(a,'equations.py')
    if args in ('all','response','static','tables'):
        python(b,'verify_all.py','--manifest')
        if args == 'static':
            python(b,'verify_all.py','--static')
        elif args != 'tables':
            python(b,'verify_all.py')
        if args != 'static':
            python(b,'check.py')
    if args in ('all','response','independent'):
        for script in ['geometry.py','radial.py','polar.py',c/'precision.py',c/'matches.py']:
            python(b,script)

if __name__ == '__main__':
    require(__debug__, 'Assertions required. Disable interpreter optimization.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scope',nargs='?',default='all',
                        choices=['integrity','tables','static','collapse','response','independent','all'])
    scope=parser.parse_args().scope
    integrity()
    records()
    if scope!='integrity':
        with tempfile.TemporaryDirectory(prefix='fluid-') as name:
            run(scope,Path(name))
    print('PASS',scope,flush=True)

