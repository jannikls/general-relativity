"""Rebuild local C++ workers with FLINT. Use --full for every integration panel."""
from pathlib import Path
import tempfile, argparse, subprocess, os, shlex, json, re
from fractions import Fraction as Q
import shutil
if not __debug__: raise RuntimeError('Run without -O')
root=Path(__file__).resolve().parent
os.chdir(root)
def compile_one(key,d):
    target=Path(d)/key
    if not target.exists():
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++20','-ffp-contract=off','-O2','-Isrc',
            *shlex.split(os.environ.get('CPPFLAGS','')),f'src/{key}.cpp','-o',target,
            *shlex.split(os.environ.get('LDFLAGS','')),'-lflint','-lgmpxx','-lgmp','-lmpfr','-lm'],check=True)
    return target
def test(d,name,full):
    print('Testing',name,flush=True)
    updated=[]
    path=root/f'data/{name}.jsonl'
    samples={}
    if not full and name in ('bands','low','fifteen'):
        for i,line in enumerate(path.open()):
            key,job,expected=json.loads(line)
            group=(key,job.split()[-1] if name!='low' else 'fixed')
            nodes=sum(int(r.split()[6]) for r in expected[int(name=='bands'):])
            if nodes:samples[group]=min(samples.get(group,(nodes,i)),(nodes,i))
        assert samples
    for i,line in enumerate(path.open()):
        key,job,expected=json.loads(line)
        prog=compile_one(key,d)
        if samples and i not in {j for _,j in samples.values()}:continue
        if samples:print(key,job,flush=True)
        obs=subprocess.check_output([prog,job],text=True).splitlines()
        updated.append([key,job,obs])
        assert len(obs)==len(expected)
        for x,y in zip(obs,expected):
            if x==y:continue
            patt=r'\[(-?\d+),(-?\d+)\]e-(\d+)'
            assert re.sub(patt,'*',x)==re.sub(patt,'*',y),(x,y)
            for a,b in zip(re.findall(patt,x),re.findall(patt,y),strict=True):
                l,h,e=map(int,a);u,v,f=map(int,b)
                assert l<=h and u<=v and e==f
                if name in ('gain','trace','loss'):
                    assert 0<h<=2*v and v<=2*h,(name,job,x,y)
                else: assert l<=v and u<=h,(job,x,y)
    if name in ('gain','trace','loss'):
        (Path(d)/(name+'.jsonl')).write_text(''.join(json.dumps(r)+'\n' for r in updated))
    print('PASS',name,'all rows' if full or name not in ('low','bands','fifteen') else 'sample only',flush=True)
def polar(d,full):
    for k,r in zip(('axisGrid','axisFine','axisPole'),('grid','refine','paired')):
        exe=compile_one(k,d)
        lines=(root/'axis'/(r+'.tsv')).read_text().splitlines()
        for line in (lines if full else lines[:2]):
            mode=3 if r!='paired' else 2
            job=' '.join(line.split()[:mode]+['1'])
            t=subprocess.check_output([exe,job],text=True)
            a,b=[tuple(map(int,re.search(r'\[(-?\d+),(-?\d+)\]e-32',s).groups())) for s in (line,t)]
            assert max(a[0],b[0])<=min(a[1],b[1])
        print('PASS',k,'all intervals' if full else 'sample only',flush=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--only',nargs='+',choices=['independent','outer','gain','trace','loss','probe','low','bands','fifteen','axis'])
    args=parser.parse_args()
    with tempfile.TemporaryDirectory() as d:
        for k in ('gain','trace','loss'):
            shutil.copyfile(root/f'data/{k}.jsonl',Path(d)/(k+'.jsonl'))
        for name in args.only or ['independent','outer','gain','trace','loss','probe','low','bands','fifteen','axis']:
            if name in ('independent','outer'):
                exe=compile_one('smallq' if name=='outer' else name,d)
                for prec in (384,512):
                    t=subprocess.check_output([exe,str(prec)],text=True)
                    if name=='independent':
                        assert 'PASS both signs and all budgets' in t
                        print(t,flush=True)
                    else:
                        from smallq import parse
                        parse(t.split('\n',1)[1],prec)
                        print('PASS fresh outer sweep',prec,flush=True)
            elif name=='axis':polar(d,args.full)
            else:test(d,name,args.full)
        if not args.only or set(args.only)&{'gain','trace','loss'}:
            import costs,smallq,csv
            loss,parts=costs.verify(Path(d))
            for kind in ('positive','brackets'):
                for row in csv.DictReader(open('data/'+kind+'.tsv'),delimiter='\t'):
                    s=int(row['spin'][-2:]); angle=int(row['degrees'])
                    if kind=='positive':
                        assert loss[s][0][(30,45,60,90).index(angle)]+Q(smallq.LIMIT[s][int(angle==90)])<Q(row['full_charge'])
                    else:assert sum(parts[s])<Q(row['cap'])
            print('PASS all fresh costs below the certified caps')
if __name__=='__main__':main()
