"""Recompute signed grid rows with two builds, then check every shared interval."""
import argparse, json, os, subprocess, sys
from pathlib import Path
from decimal import Decimal
os.chdir(Path(__file__).resolve().parent)
if not __debug__:
    raise RuntimeError('Assertions required')
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                  GRPROOF_LOCAL_MAX_THREADS='2', RADIAL_THREADS='1',
                  PYTHONDONTWRITEBYTECODE='1', KERR_GRID_ONLY='1')
os.environ.pop('KERR_STANDARD', None)

def solve(saved):
    spin = saved['spin']
    command = ['extra.py',spin] if spin in ('0','0.995') else ['run.py',spin,'release','sanitize']
    result = json.loads(subprocess.check_output([sys.executable,'-B',*command]))
    if result['spin'] != spin:
        raise ArithmeticError('spin',spin)
    for k,row in saved.items():
        if isinstance(row,list):
            for (l,u),(x,y) in zip(row,result[k],strict=True):
                if not (x<=y<=x+2 and max(x,l)<=min(y,u)):
                    raise ArithmeticError('width or intersection',spin,k,l,u,x,y)
    print(json.dumps(result,sort_keys=True,separators=(',',':')),flush=True)
    print('PASS signed-grid intervals and paired solver outputs at',spin,file=sys.stderr,flush=True)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    task = parser.add_mutually_exclusive_group(required=True)
    task.add_argument('--spin', type=Decimal, help='one of the 96 signed grid spins')
    task.add_argument('--grid', action='store_true',help='all 96 grid spins in succession')
    args = parser.parse_args()
    rows = list(map(json.loads, Path('spins.jsonl').read_text().splitlines()))
    selected = [r for r in rows if args.grid or Decimal(r['spin'])==args.spin]
    if len(selected) != (96 if args.grid else 1):
        parser.error('unknown spin or incomplete grid')
    for binary in ('release','sanitize'):
        if not Path(binary).is_file():
            parser.error('first run bash build.sh paired in a working copy')
    for saved in selected:
        solve(saved)
