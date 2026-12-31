"""Reproduce the two-event study in scratch, exporting only compact products."""
import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True,help='new output directory')
    p.add_argument('--cache',type=Path,help='existing read-only directory containing the seven raw files')
    p.add_argument('--live',action='store_true',help='also redownload the six GWOSC API records')
    p.add_argument("--osdf-first",action="store_true",help="prefer the OSDF strain mirror")
    args = p.parse_args()
    output = args.out.resolve()
    if output.exists():
        p.error('Choose a new output directory')
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        p.error('Enable assertions for this pipeline')
    cache = args.cache.resolve() if args.cache else None
    with tempfile.TemporaryDirectory(prefix='gwosc-replay-') as name:
        work = Path(name)
        for directory in ['code','data','results','tmp']:
            (work/directory).mkdir()
        for src in (ROOT/'code').glob('*.py'):
            shutil.copyfile(src,work/'code'/src.name)
        for rel in ['PLAN.md','data/inputs.csv']:
            shutil.copyfile(ROOT/rel,work/rel)
        with (work/'data/inputs.csv').open() as f:
            for row in csv.DictReader(f):
                path = Path(row['path'])
                if path.parent==Path('data') and not args.live:
                    shutil.copyfile(ROOT/path,work/path)
        env = dict(os.environ,PYTHONDONTWRITEBYTECODE='1',TMPDIR=str(work/'tmp'),
                   MPLCONFIGDIR=str(work/'tmp'/'mpl'),OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
        def run(*cmd):
            print('Running',cmd[0],flush=True)
            subprocess.run([sys.executable,'-B',*cmd],cwd=work,env=env,check=True)
        run('-c',"import sys,pathlib; sys.path.insert(0,'code'); import inputs; "
            "inputs.verify(pathlib.Path(sys.argv[1]) if sys.argv[1] else None,sys.argv[2]=='yes',sys.argv[3]=='yes')",
            str(cache or ''),'yes' if args.live else 'no','yes' if args.osdf_first else 'no')
        run('code/catalog.py')
        for step in ['generate','blind','decode','open']:
            run('code/echo.py',step)
        for script in ['ring','areas','parity','stress','verify']:
            run('code/'+script+'.py')
        output.mkdir(parents=True)
        for sub in ['data','results']:
            shutil.copytree(work/sub,output/sub)
    print('Compact products saved to',output)


if __name__=='__main__':
    main()
