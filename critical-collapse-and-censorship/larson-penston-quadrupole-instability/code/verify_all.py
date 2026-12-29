#!/usr/bin/env python3
"""Offline verification. Run from any directory with Python 3.12."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
sys.dont_write_bytecode=True
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',GRPROOF_LOCAL_MAX_THREADS='2',
                  VECLIB_MAXIMUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
base=Path(__file__).resolve().parent
os.chdir(base)
from proof import check,digest,replay,table

def manifest():
    items=[]
    for p in sorted(Path('.').rglob('*')):
        check(not p.is_symlink(),'link in package')
        if p.is_file() and p.as_posix()!='SHA256SUMS' and '__pycache__' not in p.parts:
            items.append(digest(p.read_bytes())+'  '+p.as_posix()+'\n')
    check(''.join(items).encode()==Path('SHA256SUMS').read_bytes(),'companion integrity or inventory')
    print('PASS SHA256SUMS',len(items),'files')

def diagnostic(out):
    data=list(csv.DictReader(Path('midpoints.tsv').read_text().splitlines(),delimiter='\t'))
    check(len(data)==len(out),'midpoint count')
    ratios=[]
    for i,(p,row) in enumerate(zip(out,data,strict=True),1):
        q=Q(row['q'])
        x=q*10**9
        check(i==int(row['panel']) and x*2==p.lo+p.hi,'midpoint')
        pred=p.centre(x)/10**9
        diff=Q(row['s_numerical'])-pred
        check(pred==Q(row['predictor']) and p.error==Q(row['certified_radius'])*10**9,'predictor')
        check(abs(diff-Q(row['difference']))<Q('1e-16'),'difference column')
        check(1<Q(row['lambda_s'])<2,'diagnostic index')
        ratios.append(abs(diff)*10**9/p.error)
    check(Q('.0502235')<max(ratios)<Q('.0502245')<1,'midpoint comparison')
    print('PASS all 98 numerical midpoints, maximum relative discrepancy',float(max(ratios)))

def native(sanitize):
    check(platform.system()=='Linux' and platform.machine()=='x86_64',
          'native reproduction requires x86-64 Linux, GCC and FLINT 3.0.1')
    os.environ['ASAN_OPTIONS']='quarantine_size_mb=32'
    groups=0
    with tempfile.TemporaryDirectory() as work:
        d=Path(work)
        for kind in ('visibility','anchor','small','spectrum'):
            record=json.loads(Path(kind+'.json').read_text())
            for name in record['sources']:
                if name!='visibility.release':
                    shutil.copyfile(name,d/name)
                check(digest((d/name).read_bytes())==record['sources'][name],'native source '+name)
            for i,options in enumerate(record['options'][:2 if sanitize else 1]):
                cmd=['g++',*record['flags'],*options,kind+'.cpp','-lflint','-lmpfr','-lgmp','-o','verify']
                subprocess.run(cmd,cwd=d,check=True)
                chunks=[]
                for job in record['jobs']:
                    data=subprocess.check_output(['./verify',*map(str,job['ids'])],cwd=d)
                    check(digest(data)==job['sha256'][i],kind+' job '+str(job['ids']))
                    chunks.append(data)
                    print('PASS native',kind,['release','sanitize'][i],job['ids'],flush=True)
                stream=b''.join(chunks)
                check(stream==Path(kind+'.release').read_bytes()==Path(kind+'.sanitize').read_bytes(),kind)
                if kind=='visibility':(d/'visibility.release').write_bytes(stream)
            groups+=len(record['jobs'])
    check(groups==58,'job count')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checks',action='store_true',help='symbolic, interval and independent numerical tests')
    parser.add_argument('--full',action='store_true',help='as --checks, repeating all independent numerical solves')
    parser.add_argument('--native',action='store_true',help='compile and repeat every optimized certificate group')
    parser.add_argument('--sanitize',action='store_true',help='repeat both optimized and sanitizer builds')
    args=parser.parse_args()
    manifest()
    check('void transfer(' not in Path('core.hpp').read_text(),'unneeded transfer')
    out=replay()
    check(table(out).encode()==Path('curve.tsv').read_bytes(),'table generation')
    check(sum(len(json.loads(Path(k+'.json').read_text())['jobs']) for k in ('visibility','anchor','small','spectrum'))==58,'group count')
    diagnostic(out)
    print('PASS offline certificates and predictor table',flush=True)
    if args.checks or args.full:
        subprocess.run([sys.executable,'-B','checks/independent.py',*(['--full'] if args.full else [])],check=True)
    if args.native or args.sanitize:native(args.sanitize)
    manifest()
if __name__=='__main__':main()
