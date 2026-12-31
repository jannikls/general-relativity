if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
"""Probe verifier behaviour on intact files, altered logs and injected failing checks."""
import sys,subprocess,re,shutil
from pathlib import Path
if any(Path(name).exists() for name in ('bad','probe.py','broken.py')):
    raise FileExistsError('Run in an empty working copy of the source directory')
def run(script,args,opt=False,fail=False):
    p=subprocess.run([sys.executable]+(['-O'] if opt else [])+[script+'.py']+args.split(),capture_output=True,text=True)
    msg=(p.stderr if p.returncode else p.stdout).strip().splitlines()
    print(script,args,'-O' if opt else 'default','exit',p.returncode,(msg or [''])[ -1][:105])
    if (p.returncode!=0)!=fail:raise RuntimeError('unexpected status '+p.stderr[-300:])
    if opt and fail and 'assertions' not in p.stderr:raise RuntimeError('wrong failure')
    return p.stdout
for app,args in [('compare','../logs'),('replay','256'),('dimensions','256'),('observer','256'),('modes','256 56'),('band','256 56'),('gen_signs','')]:
    run(app,args)
    run(app,args,True,True)
    probe,n=re.subn(r'\bassert [^\n]+','assert False',Path(app+'.py').read_text(),count=1)
    if n!=1: raise ValueError(app)
    Path('probe.py').write_text(probe)
    print('injected false predicate in',app)
    run('probe',args,False,True)
    run('probe',args,True,True)
run('scalar','0.1 4 14 1e-9')
run('scalar','0.1 4 14 1e-9',True,True)
for modification in ["sol.success=False","sol.t[-1]=0.5","sol.y[0,-1]=np.inf"]:
    raw=Path('scalar.py').read_text()
    marker='    if not sol.success'
    assert raw.count(marker)==1
    Path('broken.py').write_text(raw.replace(marker,'    '+modification+'\n'+marker))
    print('injected',modification)
    run('broken','0.1 4 14 1e-9',False,True)
for name in ('geometry','graviton','extra','transcript','explore','attack','paper_numbers'):
    run(name,'',True,True)
def corrupt(mode):
    p=Path('bad')
    if p.exists():shutil.rmtree(p)
    shutil.copytree('../logs',p)
    file=p/'scattering-runA.txt'
    def replace(name,fn):
        orig=name.read_text()
        res=fn(orig)
        if res==orig:raise ValueError(mode)
        name.write_text(res)
    if mode=='disjoint':replace(file,lambda s:re.sub(r'Gamma \[[^]]+\]','Gamma [0.2 +/- 0.0001]',s,count=1))
    if mode=='forbidden':replace(p/'build.log',lambda s:s.replace('propext','evil',1))
    if mode=='duplicate':replace(p/'build.log',lambda s:s.replace('Deficit.xpos','Deficit.horizon_derivative',1))
    if mode=='truncated':
        for f in p.glob('observer-*.txt'):replace(f,lambda s:'\n'.join(s.splitlines()[:2])+'\n')
    if mode=='relabel':replace(file,lambda s:s.replace('p 2 100w 75','p 1 100w 75',1))
    if mode=='no-controls':replace(p/'mutants.log',lambda s:s.splitlines()[-1]+'\n')
    if mode=='radius':replace(file,lambda s:s.replace('PASS 512 71','PASS 512 56',1))
    if mode=='extra-control':replace(p/'extra.log',lambda s:s.replace('Independent controls accepted','',1))
    if mode=='counts':
        for f in p.glob('fields-*.txt'):replace(f,lambda s:s.replace('2655 failed 0','2654 failed 1'))
    print('tamper',mode)
    for opt in (False,True):
        run('compare','bad',opt,True)
for k in ('disjoint','forbidden','duplicate','truncated','relabel','no-controls','radius','counts','extra-control'):corrupt(k)
shutil.rmtree('bad')
Path('broken.py').unlink()
Path('probe.py').unlink()
print('PASS all negative tests')
