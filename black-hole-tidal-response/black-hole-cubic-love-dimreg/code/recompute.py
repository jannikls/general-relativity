"""Recompute selected records in private working copies. Python 3.12 and python-flint 0.9."""
from pathlib import Path
import tempfile, subprocess, sys, shutil, os, json, shlex
if not __debug__:raise SystemExit('Run without -O')
home=Path(__file__).resolve().parent
reference=home/'data'
py=[sys.executable,'-B']
def confirm(name,b):
    expect=(reference/name).read_bytes()
    if name.endswith('.json'):
        assert json.loads(expect)==json.loads(b),name
    elif name.endswith('.jsonl'):
        assert list(map(json.loads,expect.splitlines()))==list(map(json.loads,b.splitlines())),name
    else:assert b==expect,name
    print('MATCH',name,flush=True)
def run(d,*cmd,data=None):
    e=dict(os.environ,TMPDIR=str(d),CLANG_MODULE_CACHE_PATH=str(d/'cache'),PYTHONDONTWRITEBYTECODE='1')
    return subprocess.check_output(list(cmd),input=data,cwd=d,env=e)
def replace(p,a,b):
    s=p.read_text()
    assert s.count(a)==1,(p,a)
    p.write_text(s.replace(a,b))
def compile_cpp(d,name,*flags):
    out=d/'program'
    args=[os.getenv('CXX','clang++'),'-O3','-std=c++17',*flags]
    if sys.platform=='darwin':args+=['-I/opt/homebrew/include','-L/opt/homebrew/lib']
    args+=shlex.split(os.getenv('CPPFLAGS',''))+[name+'.cpp','-o',out]
    if '-DMODULAR' not in flags:args+=shlex.split(os.getenv('LDFLAGS',''))+['-lflint','-lgmp']
    run(d,*args)
    return out
def stage(job,d):
    phys=d/'physical'
    chart=d/'chart'
    for folder in (phys,chart):shutil.copytree(home/folder.name,folder)
    def script(k):return run(chart,*py,k+'.py')
    def execute(k,data=None):return run(chart,compile_cpp(chart,k,'-ftrapv'),data=data)
    raw=(chart/'cases').read_bytes()+(chart/'high').read_bytes()
    if job in ('grid','rotate','extensions'):
        replace(chart/'fields.hpp','depth=19','depth=21')
    if job=='grid':
        replace(chart/'series.hpp','cap=14','cap=16')
        replace(chart/'fields.hpp','a.w/2+3','a.w/2+4')
        replace(chart/'match.cpp','nodes=W/2+4','nodes=W/2+5')
        confirm('grid.txt',execute('arbcheck')+execute('tilted')+execute('match',raw))
    elif job=='rotate':
        lines=[]
        for i,r in enumerate(raw.decode().splitlines()):
            if i not in (4,5,7,8,9,10,11,12,13,14,16,23,24,25,26):continue
            a,b,c,t=r.split()[0].split(',')
            lines.append(','.join([c,t,a,b])+' 0\n')
            if i in (9,24,25,26):lines.append(','.join([b,t,c,a])+' 0\n')
        confirm('rotate.txt',execute('match',''.join(lines).encode()))
    elif job=='gauges':
        for k,r in [('inputs','gauges'),('challenges','challenges')]:
            confirm(r+'.jsonl',execute('match',(chart/k).read_bytes()))
    elif job=='extensions':
        confirm('extensions.jsonl',execute('match',(chart/job).read_bytes()))
    elif job=='gram':
        p=chart/'tilted.cpp'
        mark='ta+=A;tb+=B0;tc+=C0;'
        replace(p,mark,mark+'for (Q u : {A,B0,dot(D,p),C0}) { for (int n=0;n<3;n++) dump<<u.str(n)<<" "; dump<<endl; }')
        replace(p,'depth=len;', 'depth=len; ofstream dump("gram");')
        p.write_text('#include <fstream>\n'+p.read_text())
        confirm('gram.txt',execute('tilted')+(chart/'gram').read_bytes())
    elif job=='physics':
        confirm('physics.txt',execute('bound')+script('physics')+script('families'))
    elif job=='controls':
        (chart/'dim').write_bytes(b''.join((reference/'grid.txt').read_bytes().splitlines(keepends=True)[-27:]))
        confirm('controls.txt',script('independent')+script('ctrl')+script('higher'))
    elif job=='perturb':
        replace(chart/'physics.py','\ncap=10\n','\ncap=12\n')
        confirm('perturb.txt',script('perturb')+script('physics'))
    elif job=='kernels':confirm('kernels.txt',script('kernels'))
    elif job=='interior':
        confirm('interior.json',run(chart,*py,'check.py',reference/'gauges.jsonl',reference/'challenges.jsonl'))
    elif job=='frames':confirm('sectors.jsonl',run(phys,*py,'frames.py'))
    elif job=='hand':confirm('hand.txt',run(phys,*py,'hand_J2.py'))
    elif job=='arb':confirm('arb.txt',run(phys,*py,'arb_cert.py'))
    elif job.split('/')[0] in ('modular','second','rational'):
        tag,_,subset=job.partition('/')
        prime={'modular':4611686018427387847,'second':2305843009213693951,'rational':0}[tag]
        rows=(phys/'rows').read_text().splitlines()
        ids=[int(p.stem) for p in sorted((reference/tag).glob('*.json'))]
        if subset:
            small=list(map(int,subset.split(',')))
            assert small and set(small)<=set(ids)
            ids=small
        for k in ('NMAX','GAUGE'):os.environ.pop(k,None)
        last=None
        for i in ids:
            precision=11 if tag=='second' else 14 if tag=='modular' and i in (44,46) else 9
            if last!=precision:
                out=compile_cpp(phys,'solver','-DKH='+str(precision),*(['-DMODULAR'] if prime else []))
                last=precision
            confirm(f'{tag}/{i:02}.json',run(phys,out,rows[i],str(prime)))
    else:raise ValueError(job)
if __name__=='__main__':
    for job in sys.argv[1:] or ['gram','kernels','hand']:
        with tempfile.TemporaryDirectory() as work:stage(job,Path(work).resolve())
