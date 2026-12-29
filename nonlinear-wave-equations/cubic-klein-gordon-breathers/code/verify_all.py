"""Offline transcript audit, local serial replay, live threshold mutants, sealed inventory."""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import re
import sys
import tempfile

if sys.flags.optimize:
    raise SystemExit("verify_all.py requires unoptimized Python (remove -O, -OO and PYTHONOPTIMIZE)")
sys.dont_write_bytecode = True
import replay as jobs
import kg3d_t4_raw as raw

root = jobs.ROOT
sha = jobs.digest
need = raw.check
FILES = set(jobs.PRODUCERS + jobs.REDUCER) | set('''README.md
replay.py kg3d_t4_raw.py verify_all.py leaves.tsv columns.tsv certificate.txt
producers.log serial.log mutations.log'''.split())
if (root/'make_figures.py').is_file():
    FILES |= {'make_figures.py','figures/convergence.tsv','figures/labels.json',
              'figures/shooting.pdf','figures/strip.pdf','figures/jump.pdf'}
PINS = {
 jobs.HEADER:'6f109ef39227f999b61a68b7ea70045bf98d3314c146e6fa5b112ccfaf3683c8',
 'producers.log':'c6b4d5fad3c6b216ab449d5de38d7b550cf32485cfe566cf8cc3ff547afc8bd6',
 'serial.log':'0623df12bd13aba24ffa131d061ff423f0d5345db62d9a0e7a45f0e4777dc3b0',
 'mutations.log':'9174458cecd37487555bc1e841204fda6760356c0e128e8e25013fe29c087b36',
}

def data(name):
    return (root/name).read_bytes()

def interval(token, places):
    match = re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-'+str(places),token)
    need(match, 'malformed decimal enclosure '+token)
    a,b = map(int, match.groups())
    need(0 <= b-a <= 2, 'wide or inverted endpoint '+token)
    return Q(a,10**places), Q(b,10**places)

def contains(token, places, point):
    a,b = interval(token,places)
    need(a <= point <= b, f'{token} misses {point}')

def bounds_by_job():
    lines = iter(data('bounds.txt').splitlines(keepends=True))
    out = {}
    for job in jobs.JOBS[:-1]:
        count = 3 if job in ('r01','r11') else 1
        out[job] = b''.join(next(lines) for _ in range(count))
        need(out[job].endswith(b'\n'), 'record boundary')
    need(next(lines,None) is None and len(out)==106,'extra or missing summaries')
    return out

def audit_leaves(out):
    boxes = raw.coverage()
    rows = iter(data('leaves.tsv').splitlines(keepends=True))
    count=0
    worst,latest = -100,0
    for i in range(48):
        key='s'+str(i)
        summary=out[key]
        records=[]
        depth=0
        indices=range(i,len(boxes),48)
        for index in indices:
            lo,hi=boxes[index]
            stop=Q(0)
            while stop<1:
                line=next(rows)
                tag,box,code,left,right,time,energy=line.decode('ascii').rstrip('\n').split('\t')
                need(tag=='leaf' and int(box)==index and re.fullmatch('1[01]{0,45}',code),'leaf address')
                level=len(code)-1
                denominator=2**level
                start=Q(int(code,2)-denominator,denominator)
                need(start==stop, 'hole, duplicate or overlap at '+box+' '+code)
                stop=start+Q(1,denominator)
                contains(left,38,lo+(hi-lo)*start)
                contains(right,38,lo+(hi-lo)*stop)
                t0,t1=interval(time,15)
                u=interval(energy,28)[1]
                need(0<t0<=t1<=48 and u < -Q(1,10**18),'fall at '+box+' '+code)
                worst=max(worst,u)
                latest=max(latest,t1)
                depth=max(depth,level)
                records.append(line)
            need(stop==1,'incomplete tree')
        expected=f'fall {i} stride=48 boxes={len(indices)}/1012 leaves={len(records)} depth={depth} 4E<-1e-18\n'
        need(summary==expected.encode(),'fall summary '+key)
        out[key]+=b''.join(records)
        count+=len(records)
    need(next(rows,None) is None and count==2128,'leaf count')
    print(f'PASS {count} leaves, complete binary partitions, max time about {float(latest):.9g}, worst 4E upper about {float(worst):.8g}')

def audit_columns(out):
    cols=raw.columns()
    rows=iter(data('columns.tsv').splitlines(keepends=True))
    maxima=[0,0,0]
    steps=0
    for i in range(48):
        key='g'+str(i)
        ids=range(i,1730,48)
        expected=f'grid {i} stride=48 columns={len(ids)}/1730 Q<1e7 dQ<1e14\n'
        need(out[key]==expected.encode(),'grid summary '+key)
        records=[]
        for index in ids:
            k,j=divmod(index,865)
            x,dx=cols[j]
            line=next(rows)
            tag,branch,col,pos,width,n,height,a,q,dq=line.decode('ascii').rstrip('\n').split('\t')
            need(tag=='column' and (int(branch),int(col))==(k,j),'column address')
            contains(pos,21,x)
            contains(width,21,dx)
            b=Q(1,65536)
            top=Q(('0.602183612','0.182807886')[k])-(b if x<b else 0)
            need(0<int(n)<2000 and interval(height,16)[0]>top,'column height')
            steps+=int(n)
            for m,(v,p,limit) in enumerate(((a,12,Q('0.95')),(q,9,10**7),(dq,6,10**14))):
                low,up=interval(v,p)
                need(0<low<=up<limit,'column bound')
                maxima[m]=max(maxima[m],up)
            records.append(line)
        out[key]+=b''.join(records)
    need(next(rows,None) is None,'extra column')
    print(f'PASS 1730 columns, {steps} vertical steps, max ratio, Q and dQ bounds (rounded)',*(f'{float(v):.7g}' for v in maxima))

def compare_log(log,files,names,out):
    lines=iter(data(log).decode('ascii').splitlines())
    need(next(lines)==jobs.GUARD,'build environment')
    for command in jobs.compile_lines():
        need(next(lines)==command,'compiler flags')
    negative=log=='mutations.log'
    if negative:
        for row in jobs.MUTATIONS:
            need(next(lines)=='mutate '+repr(row),'mutant source change')
    for f in files:
        need(next(lines)=='input '+f+' '+sha(data(f)), 'input digest '+f)
    app=next(lines)
    need(app=='run '+Path(log).stem,'run label')
    need(next(lines).startswith('tool g++ (Ubuntu 13.3.0') and
         next(lines).startswith('tool Ubuntu clang version 18.1.3 '),'compiler versions')
    unseen=set(names)
    for _ in names:
        ok,job,arch,lib,t1,gcc,t2,clang=next(lines).split()
        need(ok=='PASS' and job in unseen and arch=='x86_64' and lib=='3.0.1-3.1build1'
             and 0<float(t1)<3500 and 0<float(t2)<3500,'job provenance '+job)
        need(gcc==clang==sha(out[job]),'compiler output '+job)
        unseen.remove(job)
    need(not unseen and next(lines)=='stdout '+sha(b''.join(out[n] for n in names)),'batch digest')
    if negative:
        for row in jobs.MUTATIONS:
            need(next(lines)==jobs.rejection(row),'mutation rejection')
            print(jobs.rejection(row))
    need(next(lines,None) is None,'extra log entries')
    print('PASS',app,len(names),'paired GCC / Clang ASan+UBSan+trap streams, source and response digests')

def evidence():
    for path,pin in PINS.items():
        need(sha(data(path))==pin,'changed reference '+path)
    out=bounds_by_job()
    for j in ('0','1'):
        jobs.branch_margin('b'+j,out['b'+j])
    audit_leaves(out)
    audit_columns(out)
    out['cubic']=data('jump.txt')
    out['serial']=data('certificate.txt')
    need(out['serial'].startswith(b'certified 1012 intervals 2128 leaves 1730 columns 2 branches\n'),'certificate coverage')
    compare_log('producers.log',jobs.PRODUCERS,jobs.JOBS,out)
    compare_log('serial.log',jobs.REDUCER,['serial'],out)
    costs=raw.intervals('certificate.txt')
    labels={'arcCost':'arc_cost', 'axisCost':'axis_cost',
            'eulerCost':'euler_cost', 'qb':'return_gain_at_eps0'}
    errors={}
    for name,value,threshold,message in jobs.MUTATIONS:
        need(data('kg3d_t4_cert.cpp').count((name+'<'+value).encode())==1,'comparison '+name)
        lo,hi=map(Q,costs[labels[name]])
        limit=Q('1e-6' if name=='qb' else value)
        need(Q(threshold)<lo<=hi<limit, 'mutant does not cross the certified bound '+name)
        errors[name]=(message+'\n').encode()
    compare_log('mutations.log',jobs.REDUCER,list(errors),errors)
    print(raw.run(),end='')

# Compile one temporary copy with switchable comparison thresholds. The formulas,
# require calls and real input files are untouched. No mutation path in production.
def live():
    import subprocess
    source=data('kg3d_t4_cert.cpp').decode()
    source='#include <cstdlib>\n'+source
    for name,value,threshold,message in jobs.MUTATIONS:
        original=name+'<'+value
        need(source.count(original)==1,'mutation target '+name)
        source=source.replace(original,name+'<(std::getenv("TEST_'+name+'")?A("'+threshold+'"):'+value+')')
    with tempfile.TemporaryDirectory(prefix='kg-seal-') as tmp:
        path=Path(tmp)/'negative.cpp'
        path.write_text(source)
        exe=path.with_suffix('')
        base=jobs.local(exe,path)
        need((base.returncode,base.stdout,base.stderr)==(0,data('certificate.txt'),b''),'baseline replay')
        print('PASS local serial baseline byte identity before mutations')
        for name,value,threshold,message in jobs.MUTATIONS:
            result=subprocess.run([exe],cwd=root,capture_output=True,env={'TEST_'+name:'1'})
            need(result.returncode==1 and not result.stdout and result.stderr==(message+'\n').encode(),
                 'mutant survived or wrong failure '+name)
            print(f'PASS rejected {name} < {threshold} at "{message}" (exit 1)')

def inventory():
    names=set()
    for f in root.rglob('*'):
        path=f.relative_to(root).as_posix()
        if path.split('/')[0] == '__pycache__' or path == 'SHA256SUMS':
            continue
        need(not f.is_symlink(),'link '+path)
        if f.is_dir():
            need(path in ('include','include/grproof','figures'),'extra directory '+path)
        else:
            need(f.is_file(),'non-file '+path)
            names.add(path)
    need(names==FILES,'inventory difference '+repr(names^FILES))
    return ''.join(f'{sha(data(path))}  {path}\n' for path in sorted(names)).encode()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    choices=parser.add_mutually_exclusive_group()
    choices.add_argument('--preflight',action='store_true',help='check evidence including live archived mutant records before sealing')
    choices.add_argument('--seal',action='store_true',help='write SHA256SUMS last, refusing to replace any file')
    parser.add_argument('--live',action='store_true',help='compile and exercise four single-threshold mutants')
    opt=parser.parse_args()
    evidence()
    if opt.live:
        live()
    if opt.preflight:
        print('PASS preflight with paired archived mutation evidence')
        return
    manifest=inventory()
    dst=root/'SHA256SUMS'
    if opt.seal:
        with dst.open('xb') as f:
            f.write(manifest)
    need(not dst.is_symlink() and dst.read_bytes()==manifest,'incomplete or modified SHA256SUMS')
    print(f'PASS SHA256SUMS {len(FILES)}/{len(FILES)}')

if __name__=='__main__':
    main()
