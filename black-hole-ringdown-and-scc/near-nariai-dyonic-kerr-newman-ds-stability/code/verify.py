"""Portable replay. Stand in the extracted directory. See README.md."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import subprocess as sp,sys,os,json,tempfile,re,argparse
from damping.bounds import check_damping
os.chdir(Path(__file__).resolve().parent)
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
def need(b,msg):
    if not b: raise ValueError(msg)
def manifest():
    for line in Path('SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1)
        need(sha256(Path(f).read_bytes()).hexdigest()==h,f)
    print('File hashes verified')
def data(path):
    return json.loads(Path(path+'.json').read_text())['runs'][0]['stdout'][0]
def records():
    for name,n,total,minima in [('det',256,(1048576,1245184),[95439583380]),('paths',16,(1392056,29392896),[1659153,29563,565161784201])]:
        lines=data('modes/'+name).splitlines()
        sums=[0,0]
        vals=[]
        need(len(lines)==n,name)
        for i,line in enumerate(lines):
            a,b,c,*v=line.split()
            need(int(a)==i and len(v)==len(minima),line)
            need(int(c)==(1794*1024 if n==16 else 4864) and int(b)>0,line)
            sums[0]+=int(b); sums[1]+=int(c)
            row=[]
            for item in v:
                m=re.fullmatch(r'\[(\d+),(\d+)\]e-12',item)
                need(m and 0<int(m[1])<=int(m[2]),item)
                row.append(int(m[1]))
            vals.append(row)
        need(tuple(sums)==total and list(map(min,zip(*vals)))==minima,name)
        print(name,total,'minima in trillionths',minima)
    out=data('damping/damping')
    check_damping(out,need)
    for bad in (out.replace('362 splits','361 splits'),re.sub('B lower .*','B lower [0 +/- 1]',out)):
        try: check_damping(bad,need)
        except ValueError: continue
        raise RuntimeError('invalid damping record accepted')
    print('Damping records and negative controls passed')
def run(*a,**kwargs):
    sp.run(a,check=True,**kwargs)
def checks():
    for script in ('modes/rebuild','analysis/check','damping/geometry_test','damping/breaker','damping/scope','damping/mutations',
                   'checks/polynomial','checks/bulk','checks/real_bound','checks/cells','checks/zeros','checks/unsplit'):
        print('Running',script,flush=True)
        run(sys.executable,'-B',script+'.py')
    for f in ('block','qnm','arb_check','enclose','scalar'):
        s=sp.check_output([sys.executable,'-B','independent/'+f+'.py'])
        need(json.loads(s)==json.loads(Path('independent/'+f.replace('arb_check','arb')+'.json').read_bytes()),f)
        print('Reproduced',f,flush=True)
def sweeps(jobs,instrument):
    with tempfile.TemporaryDirectory() as work:
        for path in ('analysis/knds','analysis/wave','kernel/kernel','damping/damping','modes/radiation','modes/rows','modes/det','modes/paths'):
            name=Path(path).name
            src=Path(path+'.cpp').read_text()
            if name=='paths': src=bitmap(src)
            exe=Path(work)/name
            unit=exe.with_suffix('.cpp')
            unit.write_text(src)
            flags=['-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all','-ftrapv'] if instrument else ['-O2']
            run('clang++','-std=c++20',*flags,'-I'+str(Path(path).parent),'-Ikernel',str(unit),'-o',str(exe),'-lflint','-lgmpxx','-lgmp','-lmpfr')
            count={'det':256,'paths':16}.get(name,1)
            def job(i): return sp.check_output([str(exe)]+([str(i)] if count>1 else []),text=True)
            with ThreadPoolExecutor(max_workers=jobs) as pool:
                got=''.join(pool.map(job,range(count)))
            need(got==data(path),path+' output differs from reference platform')
            print('Matched',name,count,'shards',flush=True)
def bitmap(s):
    assert s.count("++leaves;")==1
    return s.replace('struct Cover {','''static unsigned char seen[16][64][16][1794];
struct Cover {''').replace('++leaves;','''++leaves;
          for(int X=i*16/nx;X<(i+1)*16/nx;X++)
          for(int Y=j*64/ny;Y<(j+1)*64/ny;Y++)
          for(int A=k*16/nx;A<(k+1)*16/nx;A++)
            require(!seen[X][Y][A][id]++, "duplicate");''').replace('require(cert.mass','''for(int X=0;X<16;X++)for(int Y=0;Y<64;Y++)for(int A=0;A<16;A++)
   for(int P=0;P<1794;P++)
      require(seen[X][Y][A][P]==int(X/8+2*(Y/8)==id), "missing or alien cell");
   require(cert.mass''')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Python assertions required')
    arg=argparse.ArgumentParser()
    arg.add_argument('--jobs',type=int,default=1)
    arg.add_argument('--mode',choices=('all','quick','checks','sweeps'),default='all')
    arg.add_argument('--instrument',action='store_true')
    arg.add_argument('--lean',action='store_true')
    a=arg.parse_args()
    manifest()
    records()
    run(sys.executable,'-B','checks/evidence.py')
    run(sys.executable,'-B','formula/derive.py')
    run(sys.executable,'-B','formula/structure.py')
    if a.mode in ('all','checks'): checks()
    if a.mode in ('all','sweeps'): sweeps(a.jobs,a.instrument)
    if a.lean: run('sh','lean/replay.sh')
    print('PASS',a.mode)
