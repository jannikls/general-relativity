"""Verify the standalone release in place. Does not launch C++ or access the network."""
if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
import sys,os
sys.dont_write_bytecode=True
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[v]='1'
import argparse,csv,json,re,subprocess
from fractions import Fraction as Q
from pathlib import Path
from inputs import target,root,contents,common,options,sha
from seams import verify as seams,rat
from mutations import experiments
from grproof.verify_kit import verify
import analysis_r2, bootstrap
os.chdir(root)

def run_log(code,log):
    out=subprocess.check_output([sys.executable,'-B',code])
    assert out==Path(log).read_bytes(),code
    print('PASS regenerated',log)
def transcript():
    sources,headers,jobs,paths=contents()
    files={**headers,**{k+'.cpp':v for k,v in sources.items()}}
    hashes={k:sha(v) for k,v in files.items()}
    text=Path('modal_replay.log').read_text().splitlines()
    assert text[0]=='personal jannik-21093'
    pre,app,*records,post=map(json.loads,text[1:])
    assert hashes==pre['pre']==post['post'] and common==pre['common'] and options==pre['options']
    assert app['workers_limit']==32 and app['cpu']==8 and re.fullmatch('ap-\\w+',app['app'])
    res,seen,keys={},{},set()
    for rec in records:
        if 'match' in rec:
            ix=rec['match'],rec['mode']
            assert ix not in res
            res[ix]=rec
            continue
        k,i=rec['group'],rec['i']
        assert 0<=i<len(jobs[k]) and jobs[k][i]==rec['arg'] and (k,i) not in seen
        assert rec['host']==['x86_64','13.3.0','3.0.1-3.1build1'] and rec['seconds']>=0
        assert hashes[k+'.cpp']==rec['remote_pre_post']
        assert rec['size']>0 and rec['release']==rec['sanitize']
        keys.add(rec['worker'])
        seen[k,i]=rec
    assert 1<=len(keys)<=32 and len(res)==18 and len(seen)==post['PASS']==2531
    print('PASS personal',app['app'],len(keys),'workers x 8 vCPU, pre/post source and header digests')
    for k,path in paths.items():
        data=path.read_bytes()
        offset=0
        for i in range(len(jobs[k])):
            row=seen[k,i]
            end=offset+row['size']
            assert sha(data[offset:end])==row['release']==row['sanitize']
            offset=end
        assert len(data)==offset
        digest=sha(data)
        for mode in options:
            r=res[path.name,mode]
            assert (r['total'],r['size'],r['digest'])==(len(jobs[k]),len(data),digest)
        print('PASS both builds',len(jobs[k]),path.name,len(data),digest)
    for k,expected in [('barrier',[1297,2755]),('monopole',[1500,1567])]:
        total=[0,0]
        rows=paths[k].read_text().splitlines()
        assert len(rows)==len(jobs[k])==64
        for i,row in enumerate(rows):
            parts=row.split()
            assert ' '.join(parts[:-8])==jobs[k][i]==(str(i) if k=='barrier' else f'{i//32} {i%32} 32')
            counts=list(map(int,parts[-8:]))
            assert min(counts)>0
            total[i//32]+=sum(counts)
        assert total==expected
        print('PASS',k,'leaf totals',*total)
    for k,groups in [('curves',[(1,1024,8),(0,256,8)]),('rotated',[(2,1024,16)])]:
        assert jobs[k]==[f'{f} {i} {n} 0 {m} {m}' for f,n,m in groups for i in range(n)]
    assert paths['angular'].read_text().startswith('PASS infinite rows')
    assert sum(len(v) for v in jobs.values())==len(seen)
def negatives():
    lines=Path('mutation.log').read_text().splitlines()
    assert lines[0]=='personal jannik-21093' and lines[1].startswith('app ap-') and lines[-1].startswith('PASS 4')
    logs=list(map(json.loads,lines[2:-1]))
    assert len(logs)==16
    _,tasks=experiments()
    for name,before,arg,other,arg2,msg in tasks:
        for mode in options:
            sub=[r for r in logs if r['mode']==mode and r['name']==name]
            assert len(sub)==2
            for ix,(code,inp) in enumerate([(before,arg),(other,arg2)]):
                r=sub[ix]
                assert r['pre']==r['post']==sha(code) and r['arg']==inp
                assert r['rc']==r['modified']==ix
                if ix:assert msg in r['err']
                else:assert not r['err'] and r['out']
                if name=='mass':
                    lo,hi=rat(r['out'][2:])
                    assert (lo>0 if ix else hi<0)
        print('PASS paired release and sanitizer',name,msg)
def grids():
    import math,cmath,statistics
    rays={i:[] for i in range(26)}
    results={}
    for file in ('evolution.csv','refined.csv'):
        with (target/file).open() as fp:
            for r in csv.reader(fp):
                if r[0]=='ray':
                    rays[int(r[1])].append([float(v) for v in r[2:]])
                    continue
                assert r[0]=='end'
                k=int(r[1]),int(r[2])
                assert k not in results
                results[k]=list(map(Q,r[1:]))
    assert len(results)==90
    with (target/'rates.csv').open() as fp:
        rates=list(csv.DictReader(fp))
    assert len(rates)==26
    changes=[];slopes=[]
    for i in range(26):
        rows=[results[k] for k in sorted(results) if k[0]==i]
        assert len(rows)>=3
        trace=rays[i]
        assert len(trace)==(201 if i<14 else 937)
        assert all(r[1]>.62 for r in trace)
        late=trace[len(trace)//2:]
        assert all(a[5]*b[5]>0 for a,b in zip(late,late[1:]))
        if i>=14:
            mu=float(rows[0][17])
            def corrected(row):
                v=row[0]
                K=(1/.12-(cmath.exp(2j*mu*v)/(.12+2j*mu)).real)/2 if mu else 1/.12
                return math.log(row[4]/K)+(5 if mu else 11)*math.log(v)/3
            fit=statistics.linear_regression([x[0] for x in late],[corrected(x) for x in late]).slope
            assert abs(float(rates[i]['slope_corrected'])-fit)<6e-10
            slopes.append(fit)
        for x,y in zip(rows,rows[1:]):
            assert y[1]==2*x[1] and y[2]==2*x[2] and y[9]<x[9] and y[10]<x[10]
        if i<12:
            recent=abs(rows[-1][6]/rows[-2][6]-1)
            changes.append(recent)
            if i in (2,8):
                coarse=abs(rows[1][6]/rows[2][6]-1)
                assert len(rows)==5 and (round(100*coarse),round(100000*recent))==((43,172) if i==2 else (49,197))
                print('case',i,'percent changes',f'{float(100*coarse):.6f}',f'{float(100*recent):.6f}')
    assert max(changes)<Q(22,10000)
    print('PASS 12 independent phase-corrected fits',f'{min(slopes):.9f}',f'{max(slopes):.9f}')
    print('PASS 90 grids, max latest event change',f'{100*float(max(changes)):.6f}%')

def pinned():
    pinned={}
    for line in Path('records.sha256').read_text().splitlines():
        h,f=line.split('  ')
        assert f not in pinned and sha(Path(f).read_bytes())==h,f
        pinned[f]=h
    assert set(pinned)=={p.as_posix() for p in Path('.').rglob('*') if p.suffix in
        {'.inc','.hpp','.txt','.jobs','.csv','.cpp','.log'} and p.name!='modal_replay.log' and p.name!='requirements.txt'}
    print('PASS sealed originals',len(pinned))

def schedules():
    _,_,jobs,paths=contents()
    assert jobs['angular']==['constants']
    assert jobs['evolution']==[f'{i} {level} {int(level==2)}' for level in [2,1,0] for i in range(26)]
    assert jobs['refined']==[f'{i} {level} 0' for level,ids in [(4,[2,8]),(3,[0,1,2,3,6,7,8,9,12,13])] for i in ids]
    for k in ('evolution','refined'):
        end=[r for r in csv.reader(paths[k].open()) if r[0]=='end']
        assert len(end)==len(jobs[k])
        for arg,row in zip(jobs[k],end):
            i,level,trace=map(int,arg.split())
            assert list(map(int,row[1:4]))==[i,(32 if i>=14 else 512)<<level,(1872 if i>=14 else 1600)<<level]
            if i>=12 and i<14 and level==3:assert Q(row[13])<Q('1.6e-8')
    for i,point in enumerate(paths['points'].read_text().splitlines()):
        anchor=paths['precision'].read_text().splitlines()[i].split()
        for j in (1,2):
            lo,hi=rat(point.split()[j].split('=')[1])
            l,h=rat(anchor[j])
            assert lo<l<=h<hi
    assert analysis_r2.stats()==Path('rates.csv').read_text()
    print('PASS schedules, controls, coarse vs precise points and regenerated rates')

def refusals():
    scripts=sorted(Path('.').rglob('*.py'))
    for mode in ('-O','-OO'):
        for f in scripts:
            test=subprocess.run([sys.executable,'-B',mode,str(f)],capture_output=True,timeout=10)
            assert test.returncode==1 and not test.stdout and test.stderr==b'Refusing optimized Python (-O/-OO)\n',(mode,f)
        print('PASS',mode,'refused by all',len(scripts),'Python files')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--symbolic',action='store_true',help='also recompute the full metric contractions')
    args=parser.parse_args()
    print('PASS standalone inventory',verify(root))
    pinned()
    refusals()
    transcript()
    negatives()
    seams()
    schedules()
    grids()
    bootstrap.verify()
    for script,log in [('sector_identities.py','sector.log'),('angular_identity.py','identity.log'),('angular256.py','angular256.log')]:
        run_log(script,log)
    if args.symbolic:run_log('massive_scc_r2_raw.py','symbolic.log')
    assert Path('symbolic.log').read_text().endswith('PASS 74 symbolic identities\n')
    print('PASS standalone verification')
if __name__=='__main__':main()
