"""Offline replay. Work on a private copy under this project and compare exported artifacts."""
import sys,os,subprocess,csv,json,tempfile,shutil,hashlib,math,re
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
here=Path(__file__).resolve().parents[1]
def run(path,*args,cwd=None):
    return subprocess.check_output([sys.executable,'-B',str(path),*args],cwd=cwd,text=True)
def same_mass(a,b):
    # The last bit of the logspace grid can vary with platform math libraries.
    x,y=float(a),float(b)
    return 0<x<math.inf and 0<y<math.inf and abs(x-y)<=min(math.ulp(x),math.ulp(y))
def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:
            if k=='mu':assert same_mass(a[k],b[k]),(a[k],b[k])
            else:compare(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):compare(x,y)
    elif isinstance(a,(float,int)):
        assert math.isclose(a,b,abs_tol=1.e-6,rel_tol=1.e-6),(a,b)
    else:assert a==b
def check_csv(a,b):
    rows=lambda p:list(csv.DictReader(open(p)))
    x,y=rows(a),rows(b)
    assert len(x)==len(y)
    for r,s in zip(x,y):
        assert r.keys()==s.keys()
        for k in r:
            if r[k]==s[k]:continue
            if a.name=='gw_scan.csv' and k=='mu':
                assert same_mass(r[k],s[k]),(r[k],s[k])
                continue
            assert k=='delta_nats' and abs(float(r[k])-float(s[k]))<1e-5,(a,k,r[k],s[k])
def replay(tmp,file,script,tag,workers):
    from flint import arb as R,ctx
    ctx.prec=256
    lines=run(tmp/'code'/script,file,*([str(workers)] if script=='cert.py' else []),cwd=tmp/'data').splitlines()
    def keyed(lines):
        items=[json.loads(line) for line in lines[1:]]
        assert all('fail' not in r for r in items)
        d={(r['id'],r['m'],r['alpha'],r['bits']):r for r in items}
        assert len(d)==len(items)
        return d
    current=keyed(lines)
    old=keyed((tmp/'logs'/('runA_'+tag+'.jsonl')).read_text().splitlines())
    assert current.keys()==old.keys()
    for k,r in current.items():
        s=old[k]
        if 'Re' in r:
            assert r['decision']==s['decision'] and r['label']==s['label']
            assert all(abs(R(r[z])-R(s[z]))<min(R(r['radius']),R(s['radius'])) for z in ('Re','Im'))
        else:
            assert (r['width_divisor'],r['wi_floor'])==(s['width_divisor'],s['wi_floor'])
    print('PASS live Arb',file,len(current),flush=True)
def main():
    if (here/'SHA256SUMS').exists():
        for line in (here/'SHA256SUMS').read_text().splitlines():
            h,f=line.split('  ',1);assert hashlib.sha256((here/f).read_bytes()).hexdigest()==h,f
        print('PASS SHA256SUMS')
    for p in list(here.glob('*.md'))+list((here/'code').glob('*.py')):
        if p.suffix=='.py':compile(p.read_text(),str(p),'exec')
        else:
            for path in re.findall(r'\]\(([^)#]+)',p.read_text()):
                if '://' not in path:assert (here/path).is_file(),path
    run(here/'checks/coverage.py',cwd=here)
    run(here/'checks/holdout.py',cwd=here)
    assert 'sorry' not in (here/'lean/Regge.lean').read_text()
    with tempfile.TemporaryDirectory(prefix='.verify-',dir=here) as base:
        tmp=Path(base)
        for k in ('code','data','logs','sources'):shutil.copytree(here/k,tmp/k)
        (tmp/'results').mkdir()
        print(run(tmp/'code/reduce.py').strip())
        report=json.loads(run(tmp/'code/gw.py'))
        compare(report,json.load(open(here/'results/gw.json')))
        (tmp/'results/gw.json').write_text(json.dumps(report))
        for p in (here/'results').glob('*.csv'):check_csv(p,tmp/'results'/p.name)
        assert (here/'data/gwosc.csv').read_bytes()==(tmp/'data/gwosc.csv').read_bytes()
        print('PASS offline tables and 20,000-replicate statistical checks')
        print(run(tmp/'code/tests.py').strip())
        if '--full' in sys.argv:
            replay(tmp,'all.csv','cert.py','all',int(os.getenv('JOBS','4')))
            for file,tag in [('first','strip'),('third','extra_strip'),('fourth','dd_strip'),('tiles','tiles')]:
                replay(tmp,file+'.csv','strip.py',tag,4)
if __name__=='__main__':main()
